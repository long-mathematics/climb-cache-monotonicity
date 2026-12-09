"""Exact checks for the staircase Gibbs law on permutations of 1,...,C.

This is a finite verifier, not a proof of unrestricted U. Rational input
strengths are scaled to integers; the scale shifts every permutation energy
by the same constant and leaves all covariance identities unchanged.
"""
from fractions import Fraction as F
from itertools import permutations
from math import lcm, factorial
from pathlib import Path
import json
from exact_log import LogForm, sqrt_interval, decimal_enclosure

CASES=[
    ['1','1','1'],
    ['1','7/3'],
    ['1','2','5'],
    ['1','1','1','2'],
    ['1','1','1','4'],
    ['1','2','2','5','9'],
    ['1/3','1/2','1','2','4','7'],
    ['1','1','2','3','5','8','13'],
]

def verify_case(strengths):
    strengths=[F(s) for s in strengths]
    if not 2<=len(strengths)<=7 or any(s<=0 for s in strengths):
        raise ValueError('use 2<=C<=7 and positive rational strengths')
    n=len(strengths);scale=lcm(*(s.denominator for s in strengths))
    a=[int(s*scale) for s in strengths]
    powers=[[v**r for r in range(n+1)] for v in a]
    Z=0;single=[0]*n;pair=[[0]*n for _ in range(n)]
    Zr=[[0]*n for _ in range(n)]
    Mr=[[[0]*n for _ in range(n)] for _ in range(n)]
    count=0
    for B in permutations(range(1,n+1)):
        w=1
        for i in range(n):w*=powers[i][B[i]]
        count+=1;Z+=w
        for i in range(n):
            single[i]+=w*B[i]
            Zr[i][B[i]-1]+=w
            for j in range(n):
                pair[i][j]+=w*B[i]*B[j]
                Mr[i][B[i]-1][j]+=w*B[j]
    assert count==factorial(n)
    mu=[F(v,Z) for v in single]
    rows=[]
    for tag in range(n):
        q=[F(v,Z) for v in Zr[tag]]
        assert sum(q)==1 and all(v>0 for v in q)
        assert all(q[r]**2>=q[r-1]*q[r+1] for r in range(1,n-1))
        if a[tag]==min(a): assert all(q[r]>=q[r+1] for r in range(n-1))
        if a[tag]==max(a): assert all(q[r]<=q[r+1] for r in range(n-1))
        variance=sum(q[r]*(r+1-mu[tag])**2 for r in range(n))
        direct=LogForm(mu[tag])
        for i in range(n):direct.add_log(a[i],F(pair[tag][i],Z)-mu[tag]*mu[i])
        H=[]
        for r in range(n):
            form=LogForm().add_log(Zr[tag][r])
            for i in range(n):form.add_log(a[i],-F(Mr[tag][r][i],Zr[tag][r]))
            H.append(form)
        A=LogForm(mu[tag]);covH=LogForm();c=[]
        for r in range(n):
            c.append(q[r]*(r+1-mu[tag]))
            # log q_r=log Z_r-log Z; the constant cancels since sum(c)=0.
            A.add_log(Zr[tag][r],c[-1]);covH.add(H[r],c[-1])
        assert sum(c)==0
        via_entropy=A.copy().add(covH,-1)
        assert via_entropy==direct
        K=[];cumulative=F(0);stein=LogForm()
        quad_upper=F(0)
        for r in range(n-1):
            cumulative-=c[r];K.append(cumulative)
            assert cumulative>=0
            delta=H[r+1].copy().add(H[r],-1)
            stein.add(delta,cumulative)
            delta_upper=max(F(0),delta.interval()[1])
            quad_upper+=cumulative*delta_upper**2
        assert sum(K)==variance
        assert stein==covH
        Aiv=A.interval();Div=direct.interval();Civ=covH.interval()
        sq=sqrt_interval(mu[tag]*(mu[tag]-1))
        biv=(mu[tag]-sq[1],mu[tag]-sq[0])
        assert Aiv[0]>=biv[1]
        qroot=sqrt_interval(variance*quad_upper)
        margin_lower=Aiv[0]-qroot[1]
        assert margin_lower>F(1,2)
        assert Div[0]>F(1,2)
        rows.append({
            'tag_zero_based':tag,
            'q_exact':[str(v) for v in q],
            'mu_exact':str(mu[tag]),
            'variance_exact':str(variance),
            'threshold_weights_K_exact':[str(v) for v in K],
            'D_exact_log_form':direct.json(),
            'A_interval':decimal_enclosure(Aiv),
            'D_interval':decimal_enclosure(Div),
            'entropy_covariance_interval':decimal_enclosure(Civ),
            'scalar_bound_b_interval':decimal_enclosure(biv),
            'quadratic_margin_certified_lower':decimal_enclosure((margin_lower,margin_lower))['lower'],
            'checks':{
                'positive_normalized_q':True,'tagged_log_concavity':True,
                'extreme_field_tag_rank_monotonicity_if_applicable':True,
                'direct_equals_entropy_D_exactly':True,
                'Stein_threshold_identity_exactly':True,
                'K_nonnegative_and_sum_equals_variance':True,
                'A_ge_scalar_bound_certified':True,
                'D_gt_half_certified_in_this_instance':True,
                'quadratic_margin_gt_half_certified_in_this_instance':True,
            }
        })
    return {'C':n,'input_strengths':[str(s) for s in strengths],
            'common_scale_to_integers':scale,'integer_strengths':a,
            'permutations_enumerated':count,'partition_function_integer':str(Z),
            'tags':rows}

def verify_truncated_geometric():
    examples=[]
    for rho,N,cap in [(F(9,10),200,F(518,1000)),
                      (F(99,100),3000,F(502,1000)),
                      (F(199,200),6000,F(501,1000))]:
        tail=rho**N
        mu=1/(1-rho)-N*tail/(1-tail)
        var=rho/(1-rho)**2-N*N*tail/(1-tail)**2
        A=LogForm(mu).add_log(rho,var).interval()
        sq=sqrt_interval(mu*(mu-1));b=(mu-sq[1],mu-sq[0])
        assert A[0]>F(1,2) and A[1]<cap and A[0]>=b[1]
        examples.append({'rho':str(rho),'support':[1,N],
                         'pmf':'q_r=(1-rho)*rho**(r-1)/(1-rho**N)',
                         'mu_interval':decimal_enclosure((mu,mu)),
                         'A_interval':decimal_enclosure(A),
                         'b_interval':decimal_enclosure(b),
                         'certified_half_lt_A_lt':str(cap),
                         'log_concavity':'exact: every interior q_r**2=q_(r-1)*q_(r+1)'})
    return examples

def main():
    cases=[verify_case(s) for s in CASES]
    sharpness=verify_truncated_geometric()
    report={'arithmetic':'integers, exact rationals, rational artanh logarithm enclosures, integer square-root enclosures',
            'scope':'Selected finite instances only; no unrestricted U theorem is inferred.',
            'case_count':len(cases),'tag_count':sum(c['C'] for c in cases),
            'permutation_count':sum(c['permutations_enumerated'] for c in cases),
            'cases':cases,'truncated_geometric_sharpness':sharpness}
    path=Path(__file__).with_name('staircase_identity_results.json')
    path.write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: exact staircase identities and selected inequality checks')
    print('cases:',report['case_count'],'tags:',report['tag_count'],'permutations:',report['permutation_count'])
    print('geometric sharpness examples:',len(sharpness))
    for ex in sharpness:print('rho',ex['rho'],'N',ex['support'][1],'A',ex['A_interval'])
    print('results:',path.name)
if __name__=='__main__':main()
