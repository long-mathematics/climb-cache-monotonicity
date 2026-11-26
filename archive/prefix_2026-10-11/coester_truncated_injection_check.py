"""Independent finite exhaustive check of the repeated-zero Coester extension.

This checks the explicit injection and its inverse, not just polynomial signs.
The mathematical proof is in coester_truncated_extension.tex.
"""
from collections import Counter
from itertools import permutations, product
import json


def forward(words, j, i, k):
    """Indices and alphabet symbols are all zero based."""
    L, U = len(words[i]), len(words[j])
    assert i <= k < j and L < U
    m = U-L
    active = [i if d == 0 else next(a for a, w in enumerate(words) if len(w) == d)
              for d in range(L, U)]
    assert active[0] == i
    out = list(words)
    tokens = words[j][L:]
    out[j] = words[j][:L]
    buf = (k,)
    for t in reversed(range(m)):
        a = active[t]
        if a > j:
            buf = (tokens[t],) + buf
        elif a > k:
            old = words[a][-1]
            out[a] = words[a][:-1] + (tokens[t],)
            buf = (old,) + buf
        else:
            out[a] = words[a] + buf
            buf = (tokens[t],)
    assert buf == (tokens[0],)
    return tuple(out), tokens[0]


def inverse(out, j, deficit):
    L = len(out[j])
    candidates = [(len(w), w[-1]) for w in out if len(w) > L and w[-1] < j]
    U, k = min(candidates)
    active = {j} | {a for a, w in enumerate(out) if L < len(w) <= U}
    receivers = sorted((a for a in active if a <= k), key=lambda a: len(out[a]))
    i = receivers[0]
    old_length = {a:len(out[a]) for a in active}
    old_length[j] = U
    old_length[i] = L
    for a, b in zip(receivers, receivers[1:]):
        old_length[b] = len(out[a])
    ordered = [next(a for a in active if old_length[a] == d) for d in range(L,U)]
    words = list(out)
    buf = (deficit,)
    tokens = []
    for a in ordered:
        if a <= k:
            assert len(buf) == 1
            token = buf[0]
            cut = old_length[a]
            words[a], buf = out[a][:cut], out[a][cut:]
        elif a > j:
            token, buf = buf[0], buf[1:]
        else:
            token = out[a][-1]
            old, buf = buf[0], buf[1:]
            words[a] = out[a][:-1] + (old,)
        tokens.append(token)
    assert buf == (k,)
    words[j] = out[j] + tuple(tokens)
    return tuple(words), i, k


def check(N, C):
    expected_lengths = sorted([0]*(N-C) + list(range(1,C+1)))
    images = set()
    tested = 0
    tuple_count = 0
    for slots in permutations(range(N), C):
        lengths = [0]*N
        for r, a in enumerate(slots, 1):
            lengths[a] = r
        alphabets = [list(product(range(a,N), repeat=lengths[a])) for a in range(N)]
        for words in product(*alphabets):
            tuple_count += 1
            counts = Counter(t for w in words for t in w)
            for j in range(1,N):
                for i in range(j):
                    if len(words[i]) >= len(words[j]):
                        continue
                    for k in range(i,j):
                        out, deficit = forward(words,j,i,k)
                        assert sorted(map(len,out)) == expected_lengths
                        assert all(all(t >= a for t in w) for a,w in enumerate(out))
                        d = tuple(counts[a] + (a == k) for a in range(N))
                        out_counts = Counter(t for w in out for t in w)
                        assert d == tuple(out_counts[a] + (a == deficit) for a in range(N))
                        assert deficit >= j
                        assert inverse(out,j,deficit) == (words,i,k)
                        key = (j,d,out)
                        assert key not in images, (N,C,j,d,out)
                        images.add(key)
                        tested += 1
    return {"N":N,"C":C,"word_tuples":tuple_count,"negative_objects_checked":tested,
            "all_outputs_valid":True,"all_inverses_exact":True,"no_collisions":True}


if __name__ == "__main__":
    results=[]
    for N,C in [(3,1),(3,2),(4,1),(4,2),(4,3),(5,2),(5,3)]:
        result=check(N,C)
        results.append(result)
        print(json.dumps(result),flush=True)
    with open("climb_prefix_audit_work/coester_truncated_injection_check.json","w") as f:
        json.dump(results,f,indent=2)
