"""Write reproducible machine-readable and text summaries of exact certificates."""
from pathlib import Path
import json
from certified_obstructions import covariance_case,shape_cases
from verify_entropy_trough_obstruction import verify as trough_case

def main():
    report={
      'arithmetic':'Exact integer weights, rational probabilities and coefficients, rational artanh-series logarithm enclosures, integer square-root enclosures.',
      'scope':'Four finite counterexamples to stronger proposed inequalities. None refutes U.',
      'certificates':[covariance_case()]+shape_cases()+[trough_case()]
    }
    directory=Path(__file__).parent
    (directory/'certified_obstruction_results.json').write_text(json.dumps(report,indent=2)+'\n')
    lines=['Certified conditional-entropy obstructions','',report['arithmetic'],'',report['scope'],'']
    for c in report['certificates']:
        lines+=[c['id'],'C='+str(c['C'])+', strengths='+','.join(c['input_strengths'])+', tag index='+str(c['tag_zero_based'])]
        if 'covariance_enclosure' in c:
            for key in ['covariance_enclosure','b_mu_enclosure','D_enclosure']:
                enc=c[key]
                lines += [key+': '+str(enc['decimal']),
                          'rational enclosure: ['+enc['lower_rational']+', '+enc['upper_rational']+']']
        elif 'H6_minus_H5' in c:
            for key in ['H6_minus_H5','H7_minus_H6']:
                enc=c[key]['enclosure']
                lines += [key+': '+str(enc['decimal']), 'rational enclosure: ['+enc['lower_rational']+', '+enc['upper_rational']+']']
        else:
            enc=c['enclosure'];lines += [c['exact_formula'],str(enc['decimal']),
                                        'rational enclosure: ['+enc['lower_rational']+', '+enc['upper_rational']+']']
        lines += [c['conclusion'],'']
    (directory/'certified_obstruction_results.txt').write_text('\n'.join(lines)+'\n')
    print('\n'.join(lines))
if __name__=='__main__':main()
