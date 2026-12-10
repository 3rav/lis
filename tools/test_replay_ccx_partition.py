#!/usr/bin/env python3
"""Replay report parser controls; log fixtures are synthetic, not AMD results."""
import unittest
import replay_ccx_partition as replay

HEADER="requested,solver,precon,rows,nnz,status,iterations,relative_residual,independent_relative_residual,wall_s,lis_s,iteration_s,precon_s"
CPU="\n".join((HEADER,"cpu,fgmres,ilut,60265,3629759,0,269,9e-9,9e-9,8.391,5.267,1.364,3.903"))
GPU="""LIS OpenCL: device type=GPU vendor=Advanced Micro Devices, Inc. name=gfx1200 driver=test-fixture
LIS benchmark: MFAMG interpolation basis=file rows=60265 modes=6 format=array
LIS_ILUT_RAS_SETUP rows=60265 domains=8 overlap=0 schur=0
LIS OpenCL: ISAI LS policy upper=0 mode=2 budget_pct=5 limit=10000000
LIS OpenCL: ISAI LS policy upper=1 mode=2 budget_pct=5 limit=10000000
LIS OpenCL: native ISAI selected L_cap=6 U_cap=6 target_pct=20 exact_factor_uploads=0
LIS OpenCL: native partition ISAI domains=8 rows=60265 L=100 U=101 swaps=0
LIS OpenCL: native MFAMG+ISAI selected levels=3 smooth_steps=1
LIS OpenCL: native ISAI storage=fp64 lanes=1 local=0 payload_L=1000 payload_U=1010
LIS OpenCL: GMRES trace phase=exit iter=25 budget=500 accepted=1
LIS OpenCL: native ISAI applications=25 spmv_launches=50
LIS OpenCL: profile status=accepted total_s=1.5 discovery_s=.1 gpu_precon_setup_s=.8 iterations_s=.6
LIS OpenCL: resident FGMRES certified in 25 iterations
"""+HEADER+"\nopencl,fgmres,mfamg_ilutp,60265,3629759,0,25,9e-9,8e-9,4.0,3.9,.6,3.3\n"

class ReplayTest(unittest.TestCase):
    def gpu(self,log=GPU,rc=0):
        return replay.parse(log,rc,"gpu-d8-priority",60265,3629759)
    def test_cpu(self):
        r=replay.parse(CPU,0,"cpu-ilutp",60265,3629759)
        self.assertTrue(r["accepted"])
        self.assertEqual(r["disposition"],"cpu-certified")
        self.assertEqual(r["wall_s"],8.391)
    def test_gpu_positive_parser_fixture(self):
        r=self.gpu()
        self.assertTrue(r["accepted"])
        self.assertEqual(r["payload_bytes"],2010)
        self.assertEqual(r["disposition"],"amd-resident-certified")
    def test_reject_bad_evidence(self):
        for old,new in (("type=GPU","type=CPU"),("Advanced Micro Devices, Inc.","Intel"),
                        ("spmv_launches=50","spmv_launches=49"),
                        ("domains=8 rows=60265","domains=4 rows=60265"),
                        ("budget=500","budget=240"),("budget_pct=5","budget_pct=100"),
                        ("exact_factor_uploads=0","exact_factor_uploads=1"),
                        ("8e-9,4.0","1e-4,4.0"),("8e-9,4.0","nan,4.0"),
                        ("3629759,0,25","3629758,0,25")):
            with self.subTest(old=old,new=new):
                self.assertFalse(self.gpu(GPU.replace(old,new))["accepted"])
        self.assertFalse(self.gpu(GPU,1)["accepted"])
    def test_fallback_not_gpu(self):
        log=GPU.replace("resident FGMRES certified in 25 iterations",
                        "FGMRES trial rejected; retrying on CPU")
        r=self.gpu(log)
        self.assertFalse(r["accepted"])
        self.assertEqual(r["disposition"],"cpu-fallback")
    def test_missing_result(self):
        self.assertFalse(self.gpu("setup rejected",1)["accepted"])
    def test_environment(self):
        e=replay.environment("gpu-d8-priority","basis.mtx",None)
        self.assertEqual(e["LIS_OPENCL_BENCH_RESTART"],"120")
        self.assertEqual(e["LIS_OPENCL_BENCH_MAXITER"],"500")
        self.assertEqual(e["LIS_OPENCL_BENCH_RAS_DOMAINS"],"8")
        self.assertEqual(e["LIS_OPENCL_ISAI_LS_BUDGET_PCT"],"5")
        e=replay.environment("cpu-ilutp","basis.mtx",None)
        self.assertEqual(e["LIS_OPENCL"],"0")
        self.assertNotIn("LIS_OPENCL_BENCH_MFAMG_BASIS_FILE",e)
if __name__=="__main__":unittest.main()
