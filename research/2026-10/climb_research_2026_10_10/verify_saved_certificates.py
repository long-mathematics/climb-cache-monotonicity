"""Verify the saved all-dimension CLIMB radial certificates exactly.

Run: python verify_saved_certificates.py
Needs only Python's standard library and general_radial.py beside this file.
No optimization or numerical sampling is performed.
"""
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
import json
from general_radial import injective,add,mul,scale,deriv,to_monomial,dimension_parts,majorizes,trim

HERE=Path(__file__).resolve().parent

def verify(C):
    name=f'c{C}_complete_radial_certificate.json' if C==5 else f'c{C}_radial_certificate.json'
    data=json.loads((HERE/name).read_text())
    exps=tuple(range(C,0,-1));Z=injective(exps)
    A=add(*[injective(tuple(r+(j==i) for j,r in enumerate(exps))) for i in range(C)])
    B=mul({((1,),0):1},Z)
    Q=add(mul(A,deriv(B)),scale(mul(B,deriv(A)),-1))
    mon=to_monomial(Q)
    assert mon=={tuple(l):(b,a) for l,a,b in data['monomial_terms']}
    pp=dimension_parts(mon,C)
    assert len(pp)==len(data['blocks'])
    pairs=midpoints=0
    for block,original in zip(data['blocks'],pp):
        j=block['j'];s=defaultdict(F)
        assert original=={tuple(l):F(c) for l,c in block['terms']}
        for c,a,b in block['certificate']:
            c=F(c);a=tuple(a);b=tuple(b)
            assert c>0 and a!=b and sum(a)==sum(b) and majorizes(a,b)
            assert max(len(a),len(b))<=C+1+j
            s[a]+=c;s[b]-=c;pairs+=1
        for a,b,mu in block.get('midpoint_terms',[]):
            a=tuple(a);b=tuple(b);mu=tuple(mu)
            assert len(a)==len(b)==len(mu)
            assert all(x+y==2*z for x,y,z in zip(a,b,mu))
            s[a]+=1;s[b]+=1;s[mu]-=2;midpoints+=1
        assert trim(s)==original
    # A strictly positive Muirhead term in block zero proves strictness.
    assert data['blocks'][0]['certificate']
    print(f'C={C}: exact all-N certificate verified; {pairs} Muirhead differences, {midpoints} midpoint-convexity terms.')

def verify_dual_obstruction():
    data=json.loads((HERE/'c5_complete_radial_certificate.json').read_text())
    ob=json.loads((HERE/'c5_muirhead_cone_obstruction.json').read_text())
    seeds=[tuple(l) for l in ob['upper_ideal_generators']]
    sums=[sum(F(v) for l,v in b['terms'] if any(majorizes(tuple(l),u) for u in seeds)) for b in data['blocks']]
    assert sums==list(map(F,ob['block_functional_values']))
    t=ob['witness_N']-6;factor=1;value=F(0)
    for j,c in enumerate(sums):
        value+=factor*c;factor*=t-j
    assert value==ob['witness_functional_value']<0
    print('C=5,N=36: exact dual obstruction to the ordinary Muirhead-difference cone verified; this is not a counterexample to the radial theorem.')

if __name__=='__main__':
    for C in (3,4,5):verify(C)
    verify_dual_obstruction()
