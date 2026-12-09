"""Build the three source-only DP kernels in an extracted results package."""
from pathlib import Path
import os
import subprocess

root = Path(__file__).resolve().parent
compiler = os.environ.get("CXX", "g++")
jobs = [
    ("thermal_half_unit_work/thermal_dp.cpp",
     "thermal_half_unit_work/thermal_dp_kernel.so"),
    ("entropy_min_work/group_entropy.cpp",
     "entropy_min_work/group_entropy_kernel.so"),
    ("entropy_min_work/gap_dp.cpp",
     "entropy_min_work/gap_dp_kernel.so"),
]
for source, output in jobs:
    subprocess.run([compiler, "-O3", "-std=c++17", "-shared", "-fPIC",
                    str(root/source), "-o", str(root/output)], check=True)
    print("Built", output)
