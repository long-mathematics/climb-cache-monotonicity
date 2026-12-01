"""Independent exact checks for the November 30 analytic extensions.

Uses direct injection polynomials and finite Gibbs moments, not the matching
orbit generator. Integer checks do not establish the real-exponent theorem.
"""
from fractions import Fraction as F
from itertools import permutations
from math import factorial, comb, prod
import json
from certify import context, injection, euler, gap
from check_exact import law, statistics


def generalized_kernels():
    derivatives = identities = 0
    for rows, rho in [((1,), 1), ((2,), 3), ((1,1), 2),
                      ((1,3), 1), ((1,1,2), 1), ((1,2,3), 2)]:
        c = len(rows)
        for m in range(c+1, 2*c+2):
            ctx = context(m); p = ctx.gens()
            z = injection(ctx, m, rows)
            f = z * sum(t**rho for t in p)
            g = injection(ctx, m, rows+(rho,))
            h = 2*c+1-m
            kap = 2*rho*sum(rows)*factorial(m-2)*comb(c,h)*factorial(c+1)//factorial(c+1-h)
            for ell in range(1,m):
                r = g*euler(f,p,ell)-f*euler(g,p,ell)
                q = ctx.from_dict({tuple(t-1 for t in e): v for e,v in r.terms() if min(e)>0})
                assert q(*([1]*m)) == 0
                grad = [int(q.derivative(i)(*([1]*m))) for i in range(m)]
                for j in range(1,m):
                    assert sum(grad[:j]) == kap*(m*min(ell,j)-ell*j)
                    derivatives += 1
                # Generalized maximal-support formula, independently constructed.
                if m == 2*c+1 and c <= 2:
                    rhs = ctx.constant(0)
                    for row,b in enumerate(rows):
                        parts = [a-1 for t,a in enumerate(rows) if t!=row for _ in range(2)]
                        for i in range(ell):
                            for j in range(ell,m):
                                for v in range(m):
                                    if v in (i,j): continue
                                    remaining = [a for a in range(m) if a not in (i,j,v)]
                                    J = sum((prod((p[a]**e for a,e in zip(perm,parts)),start=ctx.constant(1))
                                             for perm in permutations(remaining)),ctx.constant(0))
                                    rhs += J*(b*p[v]**(rho-1)*(p[i]*p[j])**(b-1)*(p[i]**rho-p[j]**rho)
                                              +rho*p[v]**(b-1)*(p[i]*p[j])**(rho-1)*(p[i]**b-p[j]**b))
                    assert rhs == q
                    identities += 1
    return derivatives, identities


def uniform_moments():
    coefficients = directions = 0
    for n in range(2,7):
        for c in range(1,n):
            rows = [F(r+1,3) for r in range(c)]
            B = sum(rows); rho = F(5,4)
            assignments = list(permutations(range(n),c)); count=len(assignments)
            for i in range(n):
                for j in range(n):
                    joint = sum((rows[a.index(j)] if j in a and i in a else 0 for a in assignments),F(0))/count
                    cov = joint - F(c,n)*B/n
                    expected = B*(n-c)/n**2 if i==j else -B*(n-c)/(n*n*(n-1))
                    assert cov==expected
                    coefficients += 1
            for direction in [list(range(n)),[1]+[0]*(n-1),[(-1)**i for i in range(n)]]:
                mean = F(sum(direction),n)
                scores = [sum(rows[r]*direction[i] for r,i in enumerate(a)) for a in assignments]
                es = sum(scores)/count
                u_prime = [sum(s for a,s in zip(assignments,scores) if i in a)/count-F(c,n)*es for i in range(n)]
                second_coefficient = sum(rho*F(1,n)*(direction[i]-mean)*u_prime[i] for i in range(n))
                expected = rho*B*(n-c)/F(n*n*(n-1))*sum((v-mean)**2 for v in direction)
                assert second_coefficient==expected
                directions+=1
    return coefficients,directions


def strict_miss_polynomials():
    count=0
    for n in range(2,7):
        ctx=context(n);p=ctx.gens()
        for c in range(1,n):
            D=c*(c+1)//2;z=injection(ctx,n,tuple(range(1,c+1)))
            g=injection(ctx,n,tuple(range(1,c+1))+(1,))
            baseline=(n-c)*factorial(n)//factorial(n-c)
            remainder=gap(2*sum(p[c:])*z-g-baseline*p[-1]**(D+1),n)
            assert all(v>=0 for v in remainder.coeffs())
            count+=1
    return count


def real_exponent_checks():
    # Rational exponents evaluated on exact perfect powers avoid floating point.
    count=0
    for n in range(2,7):
        for c in range(1,n):
            rows=[F(r+1,2) for r in range(c)];rho=F(3,2)
            roots=[F(1000+n-i,1000) for i in range(n)]
            # p_i = roots_i**2, giving p_i**b_r = roots_i**(r+1).
            states=law(roots,list(range(1,c+1)))
            request=[v**3 for v in roots];P=sum(request)
            for k in range(1,n):
                expected_score=sum(w*sum(rows[r] for r,i in enumerate(a) if i<k) for a,w in states)
                H=sum(w*sum(request[i] for i in a)/P for a,w in states)
                derivative=F(0)
                for a,w in states:
                    score=sum(rows[r] for r,i in enumerate(a) if i<k)
                    hit=sum(request[i] for i in a)/P
                    derivative+=w*(score-expected_score)*hit
                u=[sum(w for a,w in states if i in a) for i in range(n)]
                derivative+=rho*(sum(request[i]*u[i] for i in range(k))-H*sum(request[:k]))/P
                assert derivative>0
                count+=1
    return count


def eventual_asymptotics():
    cases = 0
    ctx = context(1); t = ctx.gens()[0]
    for n in range(2,7):
        for c in range(1,n):
            for rmax in range(1,n):
                # Tied maxima, a lower positive level, and a baseline level.
                a = [2]*rmax+[1]*((n-rmax)//2)+[0]*((n-rmax+1)//2)
                for rows,rho in [(tuple(range(1,c+1)),1), ((2,)*c,3)]:
                    z = ctx.constant(0); k = ctx.constant(0)
                    for labels in permutations(range(n),c):
                        e = sum(rows[j]*a[i] for j,i in enumerate(labels))
                        z += t**e
                        k += sum((t**(e+rho*a[i]) for i in labels),ctx.constant(0))
                    f = z*sum((t**(rho*v) for v in a),ctx.constant(0))
                    # rmax*(L F-K) avoids rational polynomial coefficients.
                    deficit = min(rmax,c)*f-rmax*k
                    de,dc = next(deficit.terms()); fe,fc = next(f.terms())
                    assert dc>0 and de[0]<fe[0]
                    derivative = t*(k.derivative(0)*f-k*f.derivative(0))
                    he,hc = next(derivative.terms())
                    assert he[0]==de[0]+fe[0]
                    assert rmax*hc==(fe[0]-de[0])*dc*fc
                    cases += 1
    return cases


if __name__=='__main__':
    d,m=generalized_kernels();h,q=uniform_moments()
    print(json.dumps({'generalized_first_gap_derivatives':d,'generalized_maximal_support_identities':m,
                      'uniform_covariances':h,'quadratic_directional_coefficients':q,
                      'strict_miss_remainder_polynomials':strict_miss_polynomials(),
                      'rational_exponent_near_uniform_derivatives':real_exponent_checks(),
                      'eventual_log_radial_asymptotics':eventual_asymptotics()},indent=2))
