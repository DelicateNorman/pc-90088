"""Independently certify position coverage from the actual schedule files.
Python 3.10+, standard library. Deliberately no import of the job generators.
"""
from collections import Counter, defaultdict
from itertools import combinations as choose
from pathlib import Path
from functools import lru_cache

if not __debug__:
    raise RuntimeError("assertions required")

U = tuple(range(17))
P = tuple(range(13))


def mask(S):
    return sum(1 << x for x in S)


def positions(m):
    return tuple(x for x in U if m >> x & 1)


def shift(xs, r):
    return tuple(sorted((x+r) % 17 for x in xs))


def orbits(n):
    seen = set()
    for s in choose(U, n):
        if s not in seen:
            orb = [shift(s,r) for r in U]
            assert len(set(orb)) == 17
            seen.update(orb)
            yield min(orb,key=mask)


def orbit_map(n):
    return {shift(s,r):(s,(-r)%17) for s in orbits(n) for r in U}


def read(file):
    jobs = defaultdict(set)
    for line in Path(file).read_text().splitlines():
        f, kind, *x = map(int,line.split())
        row = (kind, *x)
        assert row not in jobs[f]
        jobs[f].add(row)
        if file.endswith('quads.dat'):
            assert kind in (0,1) and len(x)==4
        elif kind == 1:
            assert len(x)==1
        elif kind in (10,11):
            assert len(x)==kind-6
            assert x.pop(0) in range(4 if kind==10 else 2)
        else:
            assert kind in (8,9,12,13) and len(x)==kind-4
        assert len(x)==len(set(x)) and set(x).issubset(P)
    assert set(jobs)==set(map(mask,orbits(4)))
    return jobs


def audit12(jobs):
    # Reverse the two lists. Expand every disjoint pair of stored/query
    # quadruples, then mark every high triple in its free set.
    O = orbit_map(12)
    got = defaultdict(set)
    for f, rows in jobs.items():
        free = positions(f)
        V = [v for v in U if v not in free]
        a, b = [[tuple(V[i] for i in r[1:]) for r in rows if r[0]==t] for t in [0,1]]
        assert 0 < len(a) <= 32 and b
        for x in a:
            for y in b:
                if not set(x).isdisjoint(y):
                    continue
                s,r = O[tuple(sorted(free+x+y))]
                got[s].update(choose(shift(free,r),3))
    assert set(got)==set(orbits(12))
    for occ,z in got.items():
        assert z==set(choose(occ,3)), (occ,len(z))
    print('s=12: covered high triples',sum(map(len,got.values())))

@lru_cache(None)
def hits(probes,k):
    return all(any(y & mask_x == y for y in probes)
               for mask_x in map(mask,choose(P,k)))


def audit_high(jobs):
    O = {}
    marks = defaultdict(lambda:defaultdict(set))
    full13 = set()

    def mark(s,free,high,low):
        h = len(high)+4
        if h not in O:
            O[h] = orbit_map(h)
        A,r = O[h][tuple(sorted(free+high))]
        marks[s,A][mask(shift(free,r))].add(mask(shift(low,r)))

    for f, rows in jobs.items():
        free=positions(f)
        V=[v for v in U if v not in free]
        stored={j[1] for j in rows if j[0]==1}
        q10,q11=[],[]
        for job in rows:
            k=job[0]
            if k in (10,11):
                t=job[1]
                Q=job[2:]
                high=tuple(V[x] for x in Q[:t])
                low=tuple(V[x] for x in Q[t:])
                if k==10:
                    if not t:
                        q10.append(mask(Q))
                    else:
                        mark(10,free,high,low)
                else:
                    if not t:
                        q11.append(mask(Q))
                    for a in stored.difference(Q):
                        mark(11,free,high+(V[a],),low)
            if k in (8,9):
                # The dedicated loops allow every choice of complementary lows.
                mark(10,free,tuple(V[i] for i in job[1:]),())
            if k==13:
                W=free+tuple(V[i] for i in job[1:])
                full13.add(min(shift(W,j) for j in U))
        assert hits(tuple(sorted(q10)),6)
        assert hits(tuple(sorted(q11)),7)
    assert full13=={min(shift(W,j) for j in U) for W in orbits(13)}
    print('s=13: occupied sets',len(full13))
    for s in (10,11):
        for h in range(5,40-3*s):
            trials=0
            for H in orbits(h):
                parts=marks[s,H]
                remaining=[v for v in U if v not in H]
                for exc in choose(H,39-3*s-h):
                    E=mask(exc)
                    masks={y for f in parts if f & E == E for y in parts[f]}
                    assert masks, (s,H,E)
                    if 0 in masks:
                        trials+=1
                        continue
                    for L in choose(remaining,s-h):
                        M=mask(L)
                        assert any(y & M == y for y in masks), (s,H,exc,L)
                        trials+=1
            print('s,h',s,h,'validated',trials,'cases (empty query requirement covers all lows)')
