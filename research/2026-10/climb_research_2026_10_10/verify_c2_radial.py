"""Exact algebra audit of finite-cache CLIMB capacity-two radial certificate.

These exact-value diagnostics supplement the symbolic all-N proof
reconstruction in verify_independent.py.
"""
from fractions import Fraction as Q
from itertools import permutations
from math import factorial
from random import Random

def mm(x,lam):
    n=len(x); l=len(lam)
    if n<l: raise ValueError('Partition does not fit this dimension')
    z=0
    for ind in permutations(range(n),l):
        term=1
        for i,r in zip(ind,lam):term*=x[i]**r
        z+=term
    return Q(z, factorial(n)//factorial(n-l))

def certificate(x):
    n=len(x)
    M=lambda lam:mm(x,tuple(int(z) for z in lam))
    p0=2*(M('52')-M('322'))+6*(M('43')-M('322'))
    p1=p2=Q(0)
    if n>=4:
        p1=(M('421')-M('4111'))+2*(M('331')-M('3211'))+(M('511')-M('2221'))+3*(M('421')-M('2221'))+6*(M('322')-M('2221'))
    if n>=5:
        p2=(M('3211')-M('22111'))+2*(M('31111')-M('22111'))+2*(M('2221')-M('22111'))
    return n*(n-1)*(n-2)*(p0+(n-3)*p1+(n-3)*(n-4)*p2)

def derivative_numerator(x):
    n=len(x);a,b,c,d=[sum(z**k for z in x) for k in range(1,5)]
    A=a*c+b*b-2*d;B=a*(a*b-c)
    Aprime=(n-8)*c+7*a*b
    Bprime=(2*n-3)*a*b+2*a*a*a-n*c
    return A*Bprime-Aprime*B

def direct_hit(x):
    total=sum(x)
    den=num=0
    for i,j in permutations(range(len(x)),2):
        w=x[i]*x[i]*x[j]
        den+=w;num+=w*(x[i]+x[j])
    return Q(num,total*den)

def formula_hit(x):
    a,b,c,d=[sum(z**k for z in x) for k in range(1,5)]
    return Q(a*c+b*b-2*d,a*(a*b-c))

def is_majorization(a,b):
    aa=list(map(int,a));bb=list(map(int,b));n=max(len(aa),len(bb));aa+=[0]*(n-len(aa));bb+=[0]*(n-len(bb))
    return sum(aa)==sum(bb) and all(sum(aa[:i])>=sum(bb[:i]) for i in range(1,n))

for a,b in [('52','322'),('43','322'),('421','4111'),('331','3211'),('511','2221'),('421','2221'),('322','2221'),('3211','22111'),('31111','22111'),('2221','22111')]:
    assert is_majorization(a,b),(a,b)

rng=Random(1779)
checks=0
for n in range(3,11):
    for x in [[1]*n,list(range(1,n+1)),[rng.randrange(1,11) for _ in range(n)]]:
        assert direct_hit(x)==formula_hit(x)
        lhs=derivative_numerator(x);rhs=certificate(x)
        assert lhs==rhs,(n,x,lhs,rhs)
        assert lhs>=0 and (lhs>0 or len(set(x))==1)
        checks+=1
print(f'Exact certificate checks passed: {checks}; all 10 Muirhead comparisons valid.')

# Exact failure of full Schur convexity at a positive vector, despite radial monotonicity.
x=[1,2,500,500,500,1000,1000]
a,b,c,d=[sum(z**k for z in x) for k in range(1,5)]
A=a*c+b*b-2*d;B=a*(a*b-c)
s=x[0]+x[1];t=x[0]**2+x[0]*x[1]+x[1]**2
gap=Q((x[1]-x[0])*(B*(3*a*s+4*b-8*t)-A*(2*a*a-3*a*s)),B*B)*a
assert gap<0
print('Non-Schur witness p=x/sum(x), x=',x)
print('Partial_2 H - partial_1 H =',gap,'=',float(gap))
