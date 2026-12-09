"""Dependency-free tests of the optional offline tools; no GPU required."""
import importlib.util
from pathlib import Path
import tempfile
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


class OfflineTools(unittest.TestCase):
    def test_extract(self):
        source = spv.extract(spv.HEADER.read_text(encoding="utf-8"))
        self.assertIn(b"__kernel void lis_halo_spmv(", source)
        self.assertIn(b"__kernel void sell_spmv(", source)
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

    def test_benchmark(self):
        header = "requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s\n"
        data = "opencl,cg,jacobi,3,7,0,3,1e-14,2e-14,0.2\n"
        log = "LIS OpenCL: resident CG certified in 3 iterations\n"
        self.assertTrue(bench.read_result(header + data, log, "opencl", "cg", 1e-12, 0)["valid"])
        sell = ("LIS OpenCL: device type=GPU vendor=test name=GPU driver=test\n"
                "LIS OpenCL: SELL launches=7 builds=1 fallback=0 C=32 sigma=256 slots=320\n")
        for extra, valid in ((sell, True), ("", False),
                             (sell.replace("fallback=0", "fallback=1"), False),
                             (sell.replace("type=GPU", "type=CPU"), False),
                             (sell.replace("launches=7", "launches=0"), False)):
            self.assertEqual(bench.read_result(header + data, log + extra,
                             "opencl", "cg", 1e-12, 0, "sell")["valid"], valid)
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
