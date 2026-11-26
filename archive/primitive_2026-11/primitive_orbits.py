"""Exact matching/orbit compression of CLIMB primitive kernels."""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import factorial, prod
from typing import Iterator

def orbit_data(C: int, m: int):
    """Map descending exponent shape to {exponent: pointed coefficient}.

    For any exponent vector e of shape lam, [p**e] Q_ell =
    sum(data[lam][e[i]] for i in range(ell)).
    """
    if not C+1 <= m <= 2*C+1:
        raise ValueError('C+1 <= m <= 2*C+1 required')
    h = 2*C+1-m
    raw = defaultdict(Counter)
    blue = tuple(range(1,C+1)) + (1,)
    for red_slots in combinations(range(C),h):
        unmatched_red = tuple(i for i in range(C) if i not in red_slots)
        for blue_slots in permutations(range(C+1),h):
            unmatched_blue = tuple(j for j in range(C+1) if j not in blue_slots)
            for r in range(C):
                red = tuple(i+1+(i==r) for i in range(C))
                es = []
                ds = []
                for i,j in zip(red_slots,blue_slots):
                    es.append(red[i]+blue[j]-1)
                    ds.append(red[i]-blue[j])
                for i in unmatched_red:
                    es.append(red[i]-1); ds.append(red[i])
                for j in unmatched_blue:
                    es.append(blue[j]-1); ds.append(-blue[j])
                shape = tuple(sorted(es,reverse=True))
                out = raw[shape]
                for e,d in zip(es,ds): out[e] += d
    data = {}
    for lam, marks in raw.items():
        mult = Counter(lam)
        fac = prod(factorial(n) for n in mult.values())
        pointed = {t: fac//mult[t]*marks[t] for t in mult}
        assert sum(pointed[t] for t in lam)==0
        if any(pointed.values()): data[lam]=pointed
    return data

def unique_permutations(lam: tuple[int,...]) -> Iterator[tuple[int,...]]:
    counts = Counter(lam)
    vals = tuple(sorted(counts,reverse=True))
    out = [0]*len(lam)
    def visit(i):
        if i==len(out):
            yield tuple(out); return
        for v in vals:
            if counts[v]:
                counts[v]-=1;out[i]=v
                yield from visit(i+1)
                counts[v]+=1
    yield from visit(0)

def kernels_from_orbits(C: int,m: int,data=None):
    if data is None:data=orbit_data(C,m)
    qs=[{} for _ in range(m-1)]
    for lam,pointed in data.items():
        for e in unique_permutations(lam):
            s=0
            for k in range(m-1):
                s+=pointed[e[k]]
                if s:qs[k][e]=s
    return qs

if __name__=='__main__':
    import sys,time
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from verify_climb_support_lift import support_kernels, gap_substitution
    for C in range(1,5):
        for m in range(C+1,2*C+2):
            t=time.perf_counter(); data=orbit_data(C,m)
            qs=kernels_from_orbits(C,m,data)
            assert qs==support_kernels(m,C)
            print(C,m,len(data),'orbits','PASS',round(time.perf_counter()-t,3),flush=True)
