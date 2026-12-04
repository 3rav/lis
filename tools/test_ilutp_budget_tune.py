#!/usr/bin/env python3
"""Independent policy checks for candidate generation and certified selection."""
import importlib.util
import pathlib
import sys
import unittest
spec=importlib.util.spec_from_file_location("tune", pathlib.Path(__file__).with_name("ilutp_budget_tune.py"))
tune=importlib.util.module_from_spec(spec)
spec.loader.exec_module(tune)

class Policy(unittest.TestCase):
    def test_caps(self):
        c=list(tune.candidates(100,1600,.75,[1,4,16],[2,1],[2,1],True))
        self.assertEqual(len(c),len(set(c)))
        self.assertIn((2,2,150),c)
        self.assertIn((2,1,100),c)
        self.assertTrue(all(100<=cap<=(150 if mode==2 else 100) for _,mode,cap in c))
        self.assertEqual(list(tune.candidates(101,100,.75,[1],[1,2],[1,2],True)),[])
    def test_certification(self):
        raw={"returncode":0,"peak_kib":100,"stdout":"TUNE_RESULT md=2 mode=2 cap=200 fill=180 setup_s=1 solve_s=2 iter=4 solver_status=0 residual=1e-13 known_error=-1"}
        def check(**changes):
            return tune.evaluate(dict(raw,**changes),2,2,200,100,200000,1e-12,10,3)
        good=check()
        self.assertTrue(good["accepted"])
        self.assertEqual(good["score_s"],7)
        self.assertIsNone(good["known_error"])
        self.assertFalse(tune.evaluate(raw,2,2,200,100,200000,1e-12,10,3,2)["accepted"])
        for bad in ({"returncode":1},{"returncode":124},{"peak_kib":201},{"peak_kib":None},
                    {"stdout":raw["stdout"].replace("residual=1e-13","residual=1e-2")},
                    {"stdout":raw["stdout"].replace("fill=180","fill=201")},
                    {"stdout":raw["stdout"].replace("setup_s=1","setup_s=nan")},
                    {"stdout":raw["stdout"].replace("solver_status=0","solver_status=1")},
                    {"stdout":raw["stdout"].replace("md=2","md=1")},
                    {"stdout":raw["stdout"]+"\n"+raw["stdout"]}):
            self.assertFalse(check(**bad)["accepted"],bad)
    def test_process_limits(self):
        r=tune.run_trial([sys.executable,"-c","import time; time.sleep(10)"],256*2**20,1)
        self.assertEqual(r["returncode"],124)
        r=tune.run_trial([sys.executable,"-c","a=bytearray(512*1024*1024)"],128*2**20,5)
        self.assertNotEqual(r["returncode"],0)
if __name__=="__main__":
    unittest.main()
