"""Certified finite obstructions; all signs use exact rational enclosures."""
from fractions import Fraction as F
from itertools import combinations
from exact_log import LogForm, sqrt_interval, decimal_enclosure

def rational_enclosure(iv,digits=30):
    scale=10**digits
    lo=F((iv[0].numerator*scale)//iv[0].denominator,scale)
    hi=F(-((-iv[1].numerator*scale)//iv[1].denominator),scale)
    assert lo<=iv[0]<=iv[1]<=hi
    return {'lower_rational':str(lo),'upper_rational':str(hi),
            'decimal':decimal_enclosure((lo,hi),digits)}

def covariance_case():
    C,m=15,10
    Z=0;Zr=[0]*C;Er=[0]*C;count=0
    for S in combinations(range(1,C+1),m):
        T=sum(S);w=1<<T;Z+=w;count+=1
        for r in S:Zr[r-1]+=w;Er[r-1]+=T*w
    q=[F(z,m*Z) for z in Zr]
    mu=sum((r+1)*q[r] for r in range(C))
    assert count==3003 and sum(q)==1
    cov=LogForm();energy_cov=F(0)
    for r in range(C):
        coeff=q[r]*(r+1-mu)
        cov.add_log(Zr[r],coeff)
        energy_cov+=coeff*F(Er[r],Zr[r])
    cov.add_log(2,-energy_cov)
    Div=LogForm(mu).add_log(2,energy_cov).interval()
    Civ=cov.interval()
    sq=sqrt_interval(mu*(mu-1));biv=(mu-sq[1],mu-sq[0])
    assert Civ[0]>F(11,20)
    assert biv[1]<F(513,1000)
    assert Div[0]>10
    assert all(q[r]>0 for r in range(C))
    assert all(q[r]**2>=q[r-1]*q[r+1] for r in range(1,C-1))
    return {
        'id':'C15_two_level_entropy_covariance',
        'C':C,'input_strengths':['1']*5+['2']*10,
        'fields':'x_i=log(input_strengths[i])','tag_zero_based':5,
        'tag_class':'any of the ten strength-2 labels',
        'permutation_model':'B is a permutation of 1,...,15; weight=product_i strength_i**B_i',
        'subsets_enumerated':count,
        'subset_weight':'2**sum(S), |S|=10',
        'partition_function_for_high_position_subsets':str(Z),
        'Z_r_for_high_subsets_containing_r':[str(z) for z in Zr],
        'weighted_position_sum_E_r':[str(e) for e in Er],
        'q_exact':[str(v) for v in q],'mu_exact':str(mu),
        'conditional_entropy_formula':'H_r=log(Z_r)-(E_r/Z_r)*log(2)+log(5!*9!)',
        'covariance_exact_log_form':cov.json(),
        'covariance_enclosure':rational_enclosure(Civ),
        'b_mu_enclosure':rational_enclosure(biv),
        'D_enclosure':rational_enclosure(Div),
        'certified':{'Cov_gt_0.55':True,'b_mu_lt_0.513':True,
                     'positive_log_concave_q_exact':True,'D_gt_10':True},
        'conclusion':'Both universal bounds Cov(R,H_R)<=1/2 and Cov(R,H_R)<=mu-sqrt(mu(mu-1)) are false. This example satisfies U.'
    }

def conditional_one_high(a,r):
    ranks=[s for s in range(1,5) if s!=r]
    Z=sum(a**s for s in ranks)
    M=F(sum(s*a**s for s in ranks),Z)
    return Z,M

def shape_cases():
    vals=[conditional_one_high(2,r) for r in [1,2,3]]
    dm=vals[0][1]-2*vals[1][1]+vals[2][1]
    ratio=F(vals[0][0]*vals[2][0],vals[1][0]**2)
    assert dm==F(-131,1001) and ratio==F(154,169)
    H=LogForm().add_log(ratio).add_log(2,-dm)
    Hiv=H.interval();assert Hiv[1]<0
    vals=[conditional_one_high(4,r) for r in [1,2,3]]
    dm=vals[0][1]-2*vals[1][1]+vals[2][1]
    assert dm==F(313,13041)>0
    E=LogForm().add_log(4,dm);Eiv=E.interval();assert Eiv[0]>0
    return [
      {'id':'C4_entropy_not_convex','C':4,'input_strengths':['1','1','1','2'],
       'tag_zero_based':0,'second_difference_center_rank':2,
       'quantity':'H_3-2*H_2+H_1',
       'exact_formula':'log(154/169)+(131/1001)*log(2)',
       'exact_log_form':H.json(),'enclosure':rational_enclosure(Hiv),
       'certified_sign':'negative','conclusion':'Conditional entropy need not be discretely convex.'},
      {'id':'C4_energy_not_concave','C':4,'input_strengths':['1','1','1','4'],
       'tag_zero_based':0,'second_difference_center_rank':2,
       'quantity':'e_3-2*e_2+e_1, e_r=E[x dot B | B_tag=r]',
       'exact_formula':'(313/13041)*log(4)',
       'exact_log_form':E.json(),'enclosure':rational_enclosure(Eiv),
       'certified_sign':'positive','conclusion':'Conditional energy need not be discretely concave.'}
    ]
