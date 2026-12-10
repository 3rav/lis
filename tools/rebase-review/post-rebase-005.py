#!/usr/bin/env python3
"""Accept exactly the old and new FSAI log format, with strict evidence checks."""
from pathlib import Path
for path,old,new in [
  [
    "tools/benchmark_opencl_reuse.py",
    "    nf=re.findall(r\"^LIS OpenCL: native FSAI selected cap=(\\d+) nnz=(\\d+) work=(\\d+)$\",log,re.M)",
    "    # Older evidence lacks sorted_copy; upstream reports the private CSR sorting flag.\n    nf=re.findall(r\"^LIS OpenCL: native FSAI selected cap=(\\d+) nnz=(\\d+) work=(\\d+)(?: sorted_copy=[01])?$\",log,re.M)\n    if len(nf)!=len(re.findall(r\"^LIS OpenCL: native FSAI selected\\b\",log,re.M)):\n        raise ValueError(\"malformed FSAI selection evidence\")"
  ],
  [
    "test/test_opencl_tools.py",
    "        for bad in (gpu+(ts+ta+cert)*2,gpu+(ts+cert+ta)*2+ta,",
    "        # Accept both the historical and current FSAI selection record, but\n        # reject malformed sorting flags and incorrect application counters.\n        for flag in (0,1):\n            updated=fs.rstrip()+f\" sorted_copy={flag}\\n\"\n            self.assertEqual(reuse.factor_evidence(gpu+(updated+cert+fa)*2,2,\"fsai\",3,True)[\"factor_launches\"],[6,6])\n            with self.assertRaises(ValueError):\n                reuse.factor_evidence(gpu+updated+cert+fa.replace(\"launches=6\",\"launches=5\"),1,\"fsai\",3,True)\n        for bad in (fs.rstrip()+\" sorted_copy=2\\n\", fs.rstrip()+\" sorted_copy=garbage\\n\"):\n            with self.assertRaises(ValueError):\n                reuse.factor_evidence(gpu+bad+cert+fa,1,\"fsai\",3,True)\n            with self.assertRaises(ValueError):\n                reuse.factor_evidence(gpu+bad+cert,1,\"fsai\",3,False)\n        for bad in (gpu+(ts+ta+cert)*2,gpu+(ts+cert+ta)*2+ta,"
  ]
]:
    p=Path(path);s=p.read_text()
    assert s.count(old)==1,(path,s.count(old))
    p.write_text(s.replace(old,new))
