"""Construct finite schedules for sizes 10 through 13."""
from collections import defaultdict, Counter
from itertools import combinations as C
from functools import lru_cache
from pathlib import Path

V = tuple(range(17))


def mask(S):
    return sum(1 << i for i in S)


def bits(x):
    return tuple(i for i in V if x >> i & 1)


def rot(x, r):
    return ((x << r) | (x >> (17-r))) & 131071


@lru_cache(None)
def canonical(m):
    return min((rot(m, i), i) for i in V)


def reps(n):
    return [mask(c) for c in C(V, n) if canonical(mask(c))[0] == mask(c)]


def greedy(family, universe):
    """Keep a key of maximum residual coverage, breaking ties numerically."""
    left = set(universe)
    while left:
        k = min(family, key=lambda i: (-len(family[i] & left), i))
        covered = left & family[k]
        assert covered
        yield k, covered
        left -= covered


def cover(n, out, take):
    # Guarantee some query with take vertices in every out-set.
    items = list(C(range(n), out))
    choices = defaultdict(set)
    for j, U in enumerate(items):
        for v in C(U, take):
            choices[v].add(j)
    rows = [k for k, _ in greedy(choices, range(len(items)))]
    assert all(any(set(r).issubset(v) for r in rows) for v in items)
    return rows

def make():
    todo = defaultdict(set)
    freq = Counter()
    sets4 = sorted(reps(4))
    # Work in canonical coordinates, outside positions 0..12.
    def view(f):
        F, r = canonical(f)
        D = {v: i for i, v in enumerate(bits(131071 ^ F))}
        return F, lambda x: D[(x+r) % 17]

    def least(m, candidates):
        return min(candidates, key=lambda c: (freq[canonical(mask(c))[0]], c))

    for f in sets4:
        for q in C(range(10), 3):
            todo[f].add((10, 0, *q))
    for h in [5, 6, 7, 8, 9]:
        for m in reps(h):
            A = bits(m)
            L = bits(m ^ 131071)
            if h == 5:
                omits = [(i,) for i in A]
            if h == 6:
                omits = list(C(A[:3], 2)) + list(C(A[3:], 2))
            if h == 7:
                omits = [tuple(A[(i+j)%7] for j in [0,1,3]) for i in range(7)]
            if h in (8, 9):
                B = least(m, C(A, 4))
                R = tuple(x for x in A if x not in B)
                omits = [B, R] if h == 8 else [R]
            assert all(any(set(o).isdisjoint(exc) for o in omits) for exc in C(A, 9-h))
            for o in omits:
                F, p = view(m ^ mask(o))
                H = sorted(map(p, o))
                if h == 5:
                    for j in range(0,12,3):
                        for a,b in C(L[j:j+3],2):
                            todo[F].add((10,1,*H,*sorted([p(a),p(b)])))
                if h == 6:
                    for x in L[:8]:
                        todo[F].add((10,2,*H,p(x)))
                if h == 7:
                    todo[F].add((10,3,*H))
                if h in (8,9):
                    todo[F].add((h,*H))
                    freq[F] += 1

    # Each 5-set of high vertices may include one exceptional degree.
    stored = defaultdict(set)
    for m in reps(5):
        opts = []
        for x in bits(m):
            f, p = view(m ^ (1 << x))
            opts.append((len(stored[f]), f, x, p(x)))
        for _, f, _, a in sorted(opts)[:2]:
            stored[f].add(a)

    # Select 5-subsets K hitting all 6-sets of high vertices.
    family = defaultdict(set)
    for m in reps(6):
        for a in bits(m):
            family[canonical(m ^ (1 << a))[0]].add(m)
    load = Counter()
    for K, jobs in greedy(family, reps(6)):
        # In K coordinates, A contains the possible sixth vertices.
        A = set()
        for m in sorted(jobs):
            a = next(i for i in bits(m) if canonical(m ^ (1 << i))[0] == K)
            A.add((a + canonical(m ^ (1 << a))[1]) % 17)
        opts = []
        for b in bits(K):
            f, p = view(K ^ (1 << b))
            S = stored[f] | set(map(p, A))
            opts.append((len(S)+load[f], len(S), f, p(b), S))
        _, _, f, b, stored[f] = min(opts)
        load[f] += 3
        L = [i for i in range(13) if i != b]
        for g in (L[:6], L[6:]):
            for q in C(g, 3):
                todo[f].add((11, 1, b, *q))

    quads = cover(13, 6, 4)
    for f in sets4:
        for a in stored[f]:
            todo[f].add((1, a))
        for q in quads:
            todo[f].add((11, 0, *q))

    for s in (12,13):
        for m in reps(s):
            g = mask(least(m, C(bits(m),4)))
            f,p = view(g)
            todo[f].add((s,*sorted(map(p,bits(m^g)))))
            freq[f] += 1
    return {f: sorted(todo[f]) for f in sets4}

def write():
    todo=make()
    counts=Counter(job[:2] if job[0] in (10,11) else job[:1]
                   for v in todo.values() for job in v)
    print('counts',sorted(counts.items()))
    print('stored h',sorted(Counter(sum(j[0]==1 for j in v) for v in todo.values()).items()))
    print('max load',max(sum(j[:2]==(11,1) for j in v) for v in todo.values()))
    with open('schedule.dat','w') as w:
        for f, rows in todo.items():
            for job in rows:
                print(f,*job,file=w)


if __name__=='__main__':
    write()
