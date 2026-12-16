"""Regenerate and validate the PC-90088 input. Python 3.10+; no packages."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

# Numeric offsets and labels from the frozen matrices and GH-146 support.
# DistQLDPC, revision fae495bce77d6fff2cbb308aaca0676b45c8e98e (README).
CYCLE = list(range(17))
HX = [
    ([0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     [9, 18, 36, 27, 45, 54, 65, 130, 260, 195, 325, 390, 72, 144, 288, 216, 360, 432, 1, 2, 4, 3, 5, 6, 8, 16, 32, 24, 40, 48, 64, 128, 256, 192, 320, 384]),
    ([0, 1, 3, 4, 7, 9, 8, 9, 11, 12, 15, 0, 7, 8, 10, 11, 14, 16, 5, 6, 8, 9, 12, 14, 2, 3, 5, 6, 9, 11, 1, 2, 4, 5, 8, 10],
     [9, 18, 27, 45, 36, 54, 65, 130, 195, 325, 260, 390, 64, 128, 192, 320, 256, 384, 72, 144, 216, 360, 288, 432, 8, 16, 24, 40, 32, 48, 1, 2, 3, 5, 4, 6]),
]
HZ = [
    ([0, 1, 3, 4, 7, 9, 0, 1, 3, 4, 7, 9, 0, 1, 3, 4, 7, 9, 0, 1, 3, 4, 7, 9, 0, 1, 3, 4, 7, 9, 0, 1, 3, 4, 7, 9],
     [3, 5, 1, 2, 6, 4, 24, 40, 8, 16, 48, 32, 192, 320, 64, 128, 384, 256, 27, 45, 9, 18, 54, 36, 195, 325, 65, 130, 390, 260, 216, 360, 72, 144, 432, 288]),
    ([0, 0, 0, 0, 0, 0, 8, 8, 8, 8, 8, 8, 7, 7, 7, 7, 7, 7, 5, 5, 5, 5, 5, 5, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1],
     [3, 5, 6, 1, 2, 4, 24, 40, 48, 8, 16, 32, 216, 360, 432, 72, 144, 288, 192, 320, 384, 64, 128, 256, 195, 325, 390, 65, 130, 260, 27, 45, 54, 9, 18, 36]),
]
WITNESS = [74, 112, 160, 167, 178, 185, 220, 231, 234, 246, 251, 254, 273, 279, 285, 288, 296, 299, 316, 320, 337, 363, 381, 382, 389, 397, 398, 435, 450, 466, 472, 477, 482, 503, 518, 574, 575, 579, 588, 593]
SECOND = [0, 423, 526, 36, 442, 530, 561, 592, 37, 84, 220, 236, 355, 490, 546, 593, 71, 207, 327, 342, 463, 580, 55, 221, 253, 309, 492, 564, 286, 390, 478, 17, 49, 424, 510, 206, 270, 310, 357, 476]
DIGEST = {
    'Hx': '25fa7fd848b5962155b7341ed968ed568c97c694c5aca024979a710fc6f58831',
    'Hz': '862edde5942a2d6e79cd33cb7a26c4371e18b539b46be39ef6517e053b3b6c6d',
    'X': 'eb0f20b7002398519bba113d17202c4375ac9d84cddb12a731a1de5c50733c74',
    'Z': '1893e732c7036f61ef367fae3483df123401f5f6bff5e6703f61914e9e743513',
    'schedule': 'ca2e2a1db98410e9aa8826c44e9b420b668a52e25850edc73844de5eeb704c0a',
    'quads': 'caf0e117bc11e80483403ae47dd1c2a7ab0dab68de64434434a6ac02b1ab825e',
}


def pack(s):
    return sum(1 << i for i in s)


def shift(q, r):
    return q // 17 * 17 + CYCLE[(CYCLE.index(q % 17) + r) % 17]


def expand(spec, name):
    assert sorted(CYCLE) == list(range(17))
    rows = [0] * 306
    for c, (offset, label) in enumerate(spec):
        assert len(offset) == len(label) == len(set(label)) == 36
        assert all(0 < x < 512 for x in label)
        for a, (o, w) in enumerate(zip(offset, label)):
            for t, g in enumerate(CYCLE):
                p = CYCLE[(t + o) % 17]
                for k in range(9):
                    if w >> k & 1:
                        rows[c * 153 + k * 17 + p] |= 1 << (17 * a + g)
    raw = ''.join(' '.join(str(row >> i & 1) for i in range(612)) + '\n'
                  for row in rows).encode()
    assert sha256(raw).hexdigest() == DIGEST[name]
    for i, row in enumerate(rows):
        assert pack(shift(q, 1) for q in range(612) if row >> q & 1) == rows[shift(i, 1)]
    return rows


def extend(b, v):
    while v:
        p = v.bit_length() - 1
        if p not in b:
            b[p] = v
            return True
        v ^= b[p]
    return False


def basis(R):
    b = {}
    for x in R:
        extend(b, x)
    return b


def dual(H, S):
    a, b = basis(H), basis(S)
    assert len(a) == len(b) == 305
    tags = []
    for i in range(612):
        if i not in b:
            v = 1 << i
            for j, row in sorted(b.items()):
                if (v & row).bit_count() % 2:
                    v |= 1 << j
            if extend(a, v):
                tags.append(v)
    assert len(tags) == 2 and len(basis(H + tags)) == 307
    assert not any((s & h).bit_count() % 2 for s in S for h in H + tags)
    return tags


def witness(H, S, support):
    assert len(support) == len(set(support)) == 40
    assert all(0 <= q < 612 for q in support)
    x = pack(support)
    assert not any((x & r).bit_count() % 2 for r in H)
    assert len(basis(S)) == 305 and len(basis(S + [x])) == 306

def columns(H):
    return [pack(k for k, x in enumerate(H) if x >> q & 1) for q in range(612)]


def extract(H, tags, source):
    groups = [[] for _ in CYCLE]
    for q in range(612):
        ends = []
        for c in (source, 1 - source):
            rows = [j for j in range(153) if H[c*153+j] >> q & 1]
            p, = {i % 17 for i in rows}
            ends.append((CYCLE.index(p), pack(i // 17 for i in rows)))
        (v, x), (w, y) = ends
        tag = sum((row >> q & 1) << i for i, row in enumerate(tags))
        groups[v].append((x, w, y, tag, q))
    return groups


def encode(groups):
    return ''.join('%d %d %d %d %d\n' % r for g in groups for r in g).encode()


def rank_low(words):
    b = {}
    for x in words:
        while x and (x & -x) in b:
            x ^= b[x & -x]
        if x:
            b[x & -x] = x
    return len(b)


def verify(H, S, groups, tags, source):
    assert len(groups) == 17
    direct = [0] * 306
    T = [0, 0]
    ids = []
    for u, group in enumerate(groups):
        assert len(group) == len(set(e[0] for e in group)) == 36
        for a, v, b, t, q in group:
            assert 0 < a < 512 and 0 < b < 512 and 0 <= v < 17 and 0 <= t < 4
            ids.append(q)
            for i in range(2):
                T[i] |= ((t >> i) & 1) << q
            for c, w, l in ((source, u, a), (1-source, v, b)):
                for i in range(9):
                    direct[153*c+17*i+CYCLE[w]] |= ((l >> i) & 1) << q
    assert sorted(ids) == list(range(612)) and direct == H and T == tags
    assert rank_low(S) == rank_low(H) == 305 and rank_low(H + T) == 307
    assert not any((s & t).bit_count() % 2 for s in S for t in T)
    # Independently count local words by syndrome DP (not subset generation).
    for labels in {tuple(e[0] for e in g) for g in groups}:
        dp = [[0]*512 for _ in range(8)]
        dp[0][0] = 1
        for a in labels:
            for i in range(7, 0, -1):
                for s, n in enumerate(dp[i-1]):
                    dp[i][s ^ a] += n
        assert [v[0] for v in dp] == [1, 0, 0, 48, 180, 720, 3720, 15840]

    # All 2380 original four-sets. Work with all check rows instead of 189.
    check, ext = columns(H), columns(H + T)
    nullities = {}
    for C in combinations(range(17), 4):
        qs = [e[4] for c in C for e in groups[c]]
        r = rank_low(check[q] for q in qs)
        assert rank_low(ext[q] for q in qs) == r
        assert 0 <= 144-r <= 9
        f = min(pack((x+j) % 17 for x in C) for j in range(17))
        assert nullities.setdefault(f, 144-r) == 144-r
    assert len(nullities) == 140
    return nullities


def inputs(write=False):
    X, Z = expand(HX, 'Hx'), expand(HZ, 'Hz')
    for qs in [WITNESS,SECOND]:
        witness(X,Z,qs)
        assert rank_low(Z + [pack(qs)]) == 306
    assert rank_low(Z + [pack(WITNESS),pack(SECOND)]) == 306
    assert all({shift(q,r) for q in WITNESS} != set(SECOND) for r in range(17))
    print('Original hashes OK, two Z supports of weight 40, zero syndromes, rank 305 -> 306.')
    all_null = {}
    for name, H, S, side in [('X', Z, X, 0), ('Z', X, Z, 1)]:
        tags = dual(H, S)
        groups = extract(H, tags, side)
        null = verify(H, S, groups, tags, side)
        raw = encode(groups)
        assert sha256(raw).hexdigest() == DIGEST[name]
        if write:
            Path(name+'.dat').write_bytes(raw)
        print(name, 'tags', [t.bit_count() for t in tags], 'free nullities',
              sorted(Counter(null.values()).items()))
        all_null[name] = null
    return all_null


if __name__ == '__main__':
    inputs(write=True)
