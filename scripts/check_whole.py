"""Replay the original whole-catalogue checker with failing assertions on negatives."""
import argparse
import importlib.util
import json
from pathlib import Path

root=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('original_gapcert',root/'archive/floor_2026-11-09/gapcert.py')
original=importlib.util.module_from_spec(spec);spec.loader.exec_module(original)
parser=argparse.ArgumentParser();parser.add_argument('--max-n',type=int,default=7)
args=parser.parse_args();records=[]
for n in range(2,args.max_n+1):
    for c in range(1,n):
        result=original.run(n,c)
        assert all(negative==0 for _,_,negative in result),(n,c,result)
        for cut,terms,negative in result:
            records.append({'N':n,'C':c,'split':cut,'terms':terms,'negative':negative})
        print(json.dumps({'N':n,'C':c,'results':result}),flush=True)
print(json.dumps({'polynomials':len(records),'nonzero_coefficients':sum(r['terms'] for r in records),
                  'negative_coefficients':0}),flush=True)
