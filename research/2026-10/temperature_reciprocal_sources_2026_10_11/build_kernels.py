"""Build the optional finite-sum C++ kernels relative to this package root."""
from pathlib import Path
import argparse
import subprocess

ROOT=Path(__file__).resolve().parent
KERNELS=[
    ('entropy_min_work/group_entropy.cpp','entropy_min_work/group_entropy_kernel.so'),
    ('entropy_min_work/gap_dp.cpp','entropy_min_work/gap_dp_kernel.so'),
    ('thermal_half_unit_work/thermal_dp.cpp','thermal_half_unit_work/thermal_dp_kernel.so'),
    ('temperature_reciprocal_work/renyi_group_kernel.cpp','temperature_reciprocal_work/renyi_group_kernel.so'),
]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compiler',default='g++',help='C++17 compiler executable (default: g++)')
    args=parser.parse_args()
    for source,target in KERNELS:
        subprocess.run([args.compiler,'-O3','-std=c++17','-shared','-fPIC',
                        str(ROOT/source),'-o',str(ROOT/target)],check=True)
        print('Built',target,flush=True)

if __name__=='__main__':main()
