"""Exact C=10 counterexample to a universal single-trough entropy profile.

Fields are log(3/2)*(0,0,0,1,2,2,2,2,3,4); tag a zero-field label.
There are 10!/(3!*4!)=25200 color assignments. Every sign below is
certified by exact integer enumeration and rational logarithm bounds.
"""
from itertools import combinations,permutations
from fractions import Fraction as F
from pathlib import Path
import json
from exact_log import LogForm
from certified_obstructions import rational_enclosure

def verify():
    colors=[0,0,0,1,2,2,2,2,3,4]
    C=10;M=sum((r+1)*b for r,b in enumerate(colors))
    assert M==123
    weights=[3**E*2**(M-E) for E in range(M+1)]
    Z=0;Zr=[0]*C;Tr=[0]*C;count=0
    ranks=tuple(range(1,C+1))
    for zeros in combinations(ranks,3):
        remaining=tuple(r for r in ranks if r not in zeros)
        for twos in combinations(remaining,4):
            singles=tuple(r for r in remaining if r not in twos)
            base=2*sum(twos)
            for r1,r3,r4 in permutations(singles):
                E=base+r1+3*r3+4*r4
                w=weights[E];Z+=w;count+=1
                for r in zeros:Zr[r-1]+=w;Tr[r-1]+=E*w
    assert count==25200 and sum(Zr)==3*Z
    # The conditional labeled entropy differs from the expression below
    # by the common constant log(2!*4!)-M*log(2), which cancels in differences.
    H=[LogForm().add_log(Zr[r]).add_log(F(3,2),-F(Tr[r],Zr[r])) for r in range(C)]
    up=H[5].copy().add(H[4],-1)
    down=H[6].copy().add(H[5],-1)
    up_iv=up.interval();down_iv=down.interval()
    assert up_iv[0]>0
    assert down_iv[1]<0,down_iv
    return {
        'id':'C10_entropy_not_single_trough','C':C,
        'field_exponents':colors,'base_strength':'3/2',
        'fields':'x_i=field_exponents[i]*log(3/2)',
        'input_strengths':[str(F(3,2)**b) for b in colors],
        'tag_zero_based':0,'tag_class':'any of the three minimum-field labels',
        'color_assignments_enumerated':count,
        'integer_weight':'3**E * 2**(123-E), E=sum_i field_exponents[i]*B_i',
        'partition_function_scaled_integer':str(Z),
        'Z_r_including_color_zero_at_rank_r':[str(v) for v in Zr],
        'weighted_exponent_sums_T_r':[str(v) for v in Tr],
        'q_exact':[str(F(v,3*Z)) for v in Zr],
        'conditional_entropy_formula':'H_r=log(Z_r)-(T_r/Z_r)*log(3/2)+log(2!*4!)-123*log(2)',
        'H6_minus_H5':{'exact_log_form':up.json(),'enclosure':rational_enclosure(up_iv),'certified_sign':'positive'},
        'H7_minus_H6':{'exact_log_form':down.json(),'enclosure':rational_enclosure(down_iv),'certified_sign':'negative'},
        'conclusion':'The conditional entropy profile of a minimum tag need not be single-trough: it increases from rank 5 to 6 and decreases from rank 6 to 7.'
    }

def main():
    result=verify()
    Path(__file__).with_name('entropy_trough_obstruction_result.json').write_text(json.dumps(result,indent=2)+'\n')
    print('PASS:',result['id'],'assignments:',result['color_assignments_enumerated'])
    for k in ['H6_minus_H5','H7_minus_H6']:print(k,result[k]['enclosure']['decimal'])
    print(result['conclusion'])
if __name__=='__main__':main()
