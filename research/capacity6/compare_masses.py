"""Compare every orbit with the repository's pre-existing factorial-score method."""
from pathlib import Path
import sys

from verify_expanded import independent_masses

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'zipf'))
from verify_transport import independent_masses as factorial_masses  # noqa: E402


def main():
    count = 0
    for support in range(7, 14):
        total = 0
        for cut in range(1, support):
            by_score = factorial_masses(6, support, cut)
            by_subset = independent_masses(6, support, cut)
            assert by_score == by_subset, (support, cut)
            total += len(by_score)
            count += 1
        print(f'Support {support}: {support-1} cuts, {total} nonzero orbit masses', flush=True)
    assert count == 63


if __name__ == '__main__':
    main()
