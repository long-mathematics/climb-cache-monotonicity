"""Floating-point Zipf derivative search; evidence only, not a certificate."""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'global_paths'))
from search_directions import partition


def evaluate(n, c, alphas):
    alphas = np.asarray(alphas)
    log_ranks = np.log(np.arange(1, n + 1, dtype=float))
    strengths = -alphas[:, None] * log_ranks[None, :]
    direction = np.broadcast_to(-log_ranks[None, :, None], (len(alphas), n, 1))
    rows = tuple(range(1, c + 1))
    lz, ez = partition(strengths, rows, direction)
    lg, eg = partition(strengths, rows + (1,), direction)
    lp = np.logaddexp.reduce(strengths, axis=1)
    req = np.exp(strengths - lp[:, None])
    ep = -(req * log_ranks).sum(axis=1)
    advantage = ez[:, 0] + ep - eg[:, 0]
    miss = np.exp(lg - lz - lp)
    return advantage, miss


def main():
    records = []
    start = time.monotonic()
    for c in [5, 6, 7, 8, 9, 10, 12]:
        alpha = sorted(set([.001, .01, .05, .1, .2, .3, .5, .75, 1.,
                            1.5, 2., 3., 5., 10., 30., 100.]
                           + [v / r for r in range(2, c + 2)
                              for v in [.99, 1., 1.01]]))
        for n in [c + 2, 2 * c, 10 * c]:
            advantage, miss = evaluate(n, c, alpha)
            assert np.isfinite(advantage).all()
            record = {'N': n, 'C': c, 'alphas': alpha,
                      'derivative_divided_by_miss': advantage.tolist(),
                      'miss': miss.tolist(), 'minimum': float(advantage.min()),
                      'negative_samples': int((advantage < 0).sum())}
            records.append(record)
            print(json.dumps({k: record[k] for k in ['N', 'C', 'minimum', 'negative_samples']}), flush=True)
            (Path(__file__).parent / 'results/numerical_search.json').write_text(json.dumps({
                'arithmetic': 'numpy float64; not a proof',
                'elapsed_seconds': time.monotonic() - start,
                'records': records}, indent=2) + '\n')
            if record['negative_samples']:
                raise RuntimeError('Negative sample requires independent high-precision investigation')


if __name__ == '__main__':
    main()
