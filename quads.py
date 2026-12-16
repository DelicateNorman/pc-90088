"""Additional complete size-12 schedule. Covers all triples of high sources."""
from itertools import combinations as C
from hashlib import sha256
from schedule import bits, mask, canonical, reps, rot
from collections import Counter
from functools import lru_cache


def build():
    slots = range(13)
    left, right = {}, {}
    choices = {}
    for f in reps(4):
        # Different deterministic splits on different canonical free sets.
        order = sorted(slots, key=lambda i: sha256(f'{f}:{i}'.encode()).digest())
        left[f] = set(map(mask, C(order[:6],4)))
        right[f] = set(map(mask, C(order[6:],4)))
        choices[f] = {v:i for i,v in enumerate(bits(f ^ 131071))}

    @lru_cache(None)
    def view(w, free):
        f, r = canonical(free)
        outside = bits(rot(w ^ free, r))
        t = mask(choices[f][x] for x in outside)
        return f,t

    added = 0
    for w in reps(12):
        for c in C(bits(w),3):
            h = mask(c)
            cases = [view(w,h | (1<<x)) for x in bits(w ^ h)]
            if any(any((a & t) == a and (a ^ t) in right[f] for a in left[f]) for f,t in cases):
                continue
            options = []
            for f,t in cases:
                for a in left[f]:
                    if a & t == a:
                        options.append((0,len(right[f]),f,a,t^a))
                for b in right[f]:
                    if b & t == b:
                        options.append((1,len(left[f]),f,t^b,b))
            _,_,f,a,b = min(options)
            left[f].add(a)
            right[f].add(b)
            added += 1
    print('Extra quadruples',added)
    return left, right

def write():
    a,b=build()
    with open('quads.dat','w') as w:
        for f in sorted(a):
            for z,t in enumerate((a,b)):
                for m in sorted(t[f]):
                    print(f,z,*bits(m),file=w)
    for t in a,b:
        print('quadruples',sum(map(len,t.values())),sorted(Counter(map(len,t.values())).items()))


if __name__=='__main__':
    write()
