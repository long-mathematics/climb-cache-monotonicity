"""Replay the exact C=15 entropy-covariance obstruction."""
from certified_obstructions import covariance_case
if __name__=='__main__':
    r=covariance_case()
    print('PASS:',r['id'])
    print('Cov(R,H_R):',r['covariance_enclosure']['decimal'])
    print('b(mu):',r['b_mu_enclosure']['decimal'])
    print('D:',r['D_enclosure']['decimal'])
    print(r['conclusion'])
