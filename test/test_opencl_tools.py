"""Dependency-free tests of the optional offline tools; no GPU required."""
import importlib.util
import json
from pathlib import Path
import tempfile
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "tools" / (name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


spv = load("build_opencl_spirv")
ccx = load("calculix_matrixstorage_to_mtx")
bench = load("benchmark_opencl")
qualify = load("qualify_opencl")
tune = load("benchmark_spmv_tune")
sys.path.insert(0, str(ROOT / "tools"))
reuse = load("benchmark_opencl_reuse")
sell_order = load("benchmark_opencl_sell_order")


class OfflineTools(unittest.TestCase):
    def test_extract(self):
        source = spv.extract(spv.HEADER.read_text(encoding="utf-8"))
        self.assertIn(b"__kernel void lis_halo_spmv(", source)
        fp32=spv.extract(spv.HEADER.with_name("lis_opencl_fp32.h").read_text(encoding="utf-8"),"fp32")
        self.assertIn(b"__kernel void csr_spmv_group32(",fp32)
        self.assertIn(b"__kernel void lis_amg_block32(",fp32)
        self.assertIn(b"__kernel void lis_ilu_batch32(",fp32)
        self.assertNotIn(b"double",fp32)
        self.assertNotEqual(spv.fingerprint(fp32),spv.fingerprint(source))
        self.assertNotIn(b"lis_dot_subgroup(", source)
        self.assertEqual(spv.fingerprint(b"hello"), 0x4f9f2cab)
        self.assertNotEqual(spv.fingerprint(source), spv.fingerprint(source + b"\n"))

    def test_calculix(self):
        with tempfile.TemporaryDirectory() as d:
            src, dst = Path(d) / "model.sti", Path(d) / "K.mtx"
            src.write_text("1 1 4.0D+00\n1 2 -1\n2 2 3\n2 3 -2\n3 3 5\n")
            self.assertEqual(ccx.convert(src, dst), (3, 5))
            self.assertEqual(dst.read_text(), "%%MatrixMarket matrix coordinate real symmetric\n"
                             "3 3 5\n1 1 4\n2 1 -1\n2 2 3\n3 2 -2\n3 3 5\n")
            original = dst.read_bytes()
            for bad in ("1 1 4\n1 1 4\n", "2 1 1\n", "1 1 NaN\n",
                        "1 1 3\n1 3 2\n3 3 4\n", ""):
                src.write_text(bad)
                with self.assertRaises(ValueError):
                    ccx.convert(src, dst)
                self.assertEqual(dst.read_bytes(), original)

    def test_hardware_device_diagnostics(self):
        gpu = "LIS OpenCL: device type=GPU vendor=test name=GPU driver=test\n"
        cpu = "LIS OpenCL: device type=CPU vendor=test name=CPU driver=test\n"
        self.assertTrue(qualify.gpu_only(gpu))
        self.assertTrue(qualify.gpu_only(gpu + gpu))
        self.assertFalse(qualify.gpu_only(""))
        self.assertFalse(qualify.gpu_only(cpu))
        self.assertFalse(qualify.gpu_only(gpu + cpu))
        self.assertFalse(qualify.gpu_only("prefix " + gpu))

    def test_tuning_vector_and_budget(self):
        cert = "LIS OpenCL: resident CG certified in 12 iterations\n"
        vector = "LIS OpenCL: SpMV vector launches=12 local=128 lanes=8\n"
        measured = "LIS OpenCL: CG SpMV tune baseline=2 selected=3 probes=16 scalar_s=0.2 group_s=0.2 fused_s=0.2 vector_s=0.1 overhead_s=0.3\n"
        self.assertEqual(tune.parse_log(cert + vector + measured, True), (12, "vector", 0.3))
        scalar = "LIS OpenCL: SpMV launches scalar=12 group=0 local=0\n"
        fused = "LIS OpenCL: CG fused SpMV/DOT launches=12\n"
        old = "LIS OpenCL: CG SpMV tune baseline=2 selected=2 probes=8 scalar_s=0.2 group_s=-1 fused_s=0.1 overhead_s=0.3\n"
        self.assertEqual(tune.parse_log(cert + scalar + fused + old, True), (12, "fused", 0.3))
        self.assertEqual(tune.parse_log(cert + scalar + fused + old.replace("probes=8", "probes=0"), True), (12, "fused", 0.3))
        with self.assertRaises(ValueError):
            tune.parse_log(cert + vector + measured.replace("selected=3", "selected=0"), True)
        with self.assertRaises(ValueError):
            tune.parse_log(cert + vector.replace("launches=12", "launches=11") + measured, True)

    def test_repeated_certifications_and_windows_executable(self):
        header = "requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s\n"
        data = "opencl,cg,jacobi,3,7,0,3,1e-14,2e-14,0.2\n"
        log = "LIS OpenCL: device type=GPU vendor=test name=GPU driver=test\nLIS OpenCL: resident CG certified in 3 iterations\nLIS OpenCL: profile status=accepted total_s=0.1\n"
        self.assertEqual(len(reuse.samples((header+data)*3,log*3,"cg","jacobi",1e-12,3,0)),3)
        with self.assertRaises(ValueError):
            reuse.samples((header+data)*3,log*2,"cg","jacobi",1e-12,3,0)
        with self.assertRaises(ValueError):
            reuse.samples((header+data)*3,log.replace("3 iterations", "2 iterations")*3,"cg","jacobi",1e-12,3,0)
        mixed=log.replace("3 iterations\n","3 iterations (mixed)\n").replace("LIS OpenCL: profile status=accepted total_s=0.1\n","")
        self.assertEqual(len(reuse.samples((header+data)*3,mixed*3,"cg","jacobi",1e-12,3,0,"mixed")),3)
        with self.assertRaises(ValueError):
            reuse.samples((header+data)*3,mixed*3,"cg","jacobi",1e-12,3,0,"fp32")
        self.assertEqual(len(reuse.cpu_samples((header+data.replace("opencl","cpu"))*3,"","cg","jacobi",1e-12,3,0)),3)
        with self.assertRaises(ValueError):
            reuse.cpu_samples((header+data.replace("opencl","cpu"))*3,mixed,"cg","jacobi",1e-12,3,0)
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "test_opencl_csr.exe"
            path.touch()
            self.assertEqual(qualify.executable(Path(d),"test_opencl_csr"),path.resolve())

    def test_native_sell_order_witness(self):
        gpu = "LIS OpenCL: device type=GPU vendor=test name=GPU driver=test\n"
        row = "LIS OpenCL: SELL order witness precision=fp64 order=row launches=3 fallback=0\n"
        self.assertEqual(sell_order.witness(gpu+row*2,"row","fp64",2,"test","GPU")[1],[3,3])
        for log in (gpu+row, gpu+row.replace("fallback=0","fallback=1")*2,
                    gpu+row.replace("order=row","order=column")*2,
                    gpu.replace("type=GPU","type=CPU")+row*2):
            with self.assertRaises(ValueError):
                sell_order.witness(log,"row","fp64",2,"test","GPU")
        self.assertEqual(sell_order.schedule(2, True)[0],("ab",("monolithic","tiled")))
        tiled = "LIS OpenCL: SELL tiles precision=fp64 budget_bytes=8192 tiled_calls=3 tile_launches=9\n"
        self.assertEqual(sell_order.tile_witness(tiled*2,"fp64",[3,3],"8")[0]["tile_launches"],9)
        self.assertEqual(sell_order.tile_witness("","fp64",[3],"0"),[])
        for log, budget in ((tiled,"0"),("", "8"),(tiled,"4"),(tiled.replace("tiled_calls=3","tiled_calls=2"),"8")):
            with self.assertRaises(ValueError):
                sell_order.tile_witness(log,"fp64",[3],budget)
        plan=sell_order.schedule(4)
        self.assertEqual([x[0] for x in plan],["ab","ba","aa","ab","ba"])
        self.assertEqual(sell_order.describe([1.,2.,3.,4.])["median"],2.5)
        with self.assertRaises(ValueError):
            sell_order.schedule(3)

    def test_native_sell_order_end_to_end_fixture(self):
        # The executable is Python and the input file is a fixture program.
        # This exercises the real parser/process orchestration, not a GPU.
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            fixture=root/"fixture.py"
            fixture.write_text(
                "import os,sys\n"
                "order=os.environ['LIS_OPENCL_SELL_ORDER']\n"
                "budget=os.environ['LIS_OPENCL_SELL_LLC_KIB']\n"
                "precision=os.environ['LIS_OPENCL_PRECISION']\n"
                "repeats=int(os.environ['LIS_OPENCL_BENCH_REUSE_REPEATS'])\n"
                "cache=os.environ['LIS_OPENCL_CONTEXT_CACHE']=='1'\n"
                "solver,precon=sys.argv[2:4]\n"
                "label={'fp64':'','fp32':' (FP32)','mixed':' (mixed)'}[precision]\n"
                "tag='fp64' if precision=='fp64' else 'fp32'\n"
                "for i in range(repeats):\n"
                " print('LIS OpenCL: device type=GPU vendor=test name=GPU driver=test',file=sys.stderr)\n"
                " if i and cache: print('LIS OpenCL: '+('' if tag=='fp64' else 'FP32 ')+'context cache hit',file=sys.stderr)\n"
                " print('LIS OpenCL: resident CG certified in 3 iterations'+label,file=sys.stderr)\n"
                " if tag=='fp64': print('LIS OpenCL: profile status=accepted total_s=0.1',file=sys.stderr)\n"
                " print('LIS OpenCL: SELL order witness precision='+tag+' order='+order+' launches=3 fallback=0',file=sys.stderr)\n"
                " if budget!='0': print('LIS OpenCL: SELL tiles precision='+tag+' budget_bytes='+str(8192 if budget=='auto' else 1024*int(budget))+' tiled_calls=3 tile_launches=9',file=sys.stderr)\n"
                " print('requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s')\n"
                " print('opencl,'+solver+','+precon+',3,7,0,3,1e-14,2e-14,'+('2' if order=='row' else '1'))\n",
                encoding="utf-8")
            args=[sys.executable,str(fixture),"--expect-vendor","test","--expect-device-name","GPU",
                  "--rounds","2","--repeats","5"]
            for precision in ("fp64","fp32","mixed"):
                out=root/precision
                self.assertEqual(sell_order.main(args+["--precision",precision,"--out",str(out)]),0)
                data=json.loads((out/"sell-order.json").read_text())
                self.assertEqual(data["summary"]["strict_iteration_ratio"]["median"],2.0)
                self.assertEqual(data["summary"]["control_wall_ratio"],1.0)
                self.assertFalse(data["hardware_cache_hits_measured"])
                self.assertEqual(len(data["pairs"]),3)
            out=root/"tiles"
            self.assertEqual(sell_order.main(args+["--tile-budget","8","--out",str(out)]),0)
            data=json.loads((out/"sell-order.json").read_text())
            self.assertEqual(data["comparison"],"tiling")
            self.assertEqual(data["selected_tile_budget_bytes"],8192)
            self.assertEqual(data["summary"]["strict_iteration_ratio"]["median"],1.0)
            self.assertTrue(all(s["order"]=="column" for p in data["pairs"] for s in p["sessions"]))
            out=root/"wrong-device"
            self.assertEqual(sell_order.main(args+["--expect-device-name","wrong","--out",str(out)]),1)
            data=json.loads((out/"sell-order.json").read_text())
            self.assertIsNone(data["summary"])
            self.assertTrue(data["errors"])

    def test_structure_cache_sequence(self):
        def case(i, hit):
            return (f"structure-cache case={i}\n" + ("LIS OpenCL: context cache hit\n" if i else "")
                    + ("LIS OpenCL: CG SpMV tune reused selected=2\n" if hit else
                       "LIS OpenCL: CG SpMV tune baseline=2 selected=2 probes=12\n")
                    + "LIS OpenCL: resident CG certified in 4 iterations\n"
                    + "LIS OpenCL: profile status=accepted total_s=0.1\n")
        passed = "PASS: changed-value and changed-pattern CSR solutions\n"
        self.assertTrue(qualify.structure_cache_ok(case(0,False)+case(1,True)+case(2,False)+passed))
        self.assertFalse(qualify.structure_cache_ok(case(0,False)+case(1,False)+case(2,True)+passed))
        self.assertFalse(qualify.structure_cache_ok(case(0,False)+case(1,True)+passed))
        self.assertFalse(qualify.structure_cache_ok(case(0,False)+case(1,True)+case(2,False)))

    def test_benchmark(self):
        header = "requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s\n"
        data = "opencl,cg,jacobi,3,7,0,3,1e-14,2e-14,0.2\n"
        log = "LIS OpenCL: resident CG certified in 3 iterations\n"
        self.assertTrue(bench.read_result(header + data, log, "opencl", "cg", 1e-12, 0)["valid"])
        self.assertFalse(bench.read_result(header + data, "", "opencl", "cg", 1e-12, 0)["valid"])
        self.assertFalse(bench.read_result(header + data, log, "opencl", "cg", 1e-12, 1)["valid"])
        self.assertFalse(bench.read_result(header + data.replace("1e-14", "1e-3"), log,
                                           "opencl", "cg", 1e-12, 0)["valid"])
        self.assertFalse(bench.read_result(header + data.replace("2e-14", "1e-3"), log,
                                           "opencl", "cg", 1e-12, 0)["valid"])
        self.assertFalse(bench.read_result(header + data.replace(",0,3,", ",1,3,"), log,
                                           "opencl", "cg", 1e-12, 0)["valid"])
        self.assertTrue(bench.read_result(header + data.replace("opencl", "cpu"), "",
                                          "cpu", "cg", 1e-12, 0)["valid"])


if __name__ == "__main__":
    unittest.main()
