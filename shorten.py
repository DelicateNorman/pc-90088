"""Cross-check by shortening to five whole sources. No tags, four-set
projections, split tables or local word lists enter this calculation."""
from itertools import combinations
from collections import Counter


def pivots(rows):
    P={}
    for w in rows:
        while w:
            i=w&-w
            if i not in P:
                P[i]=w
                break
            w^=P[i]
    return P


def shorten(H,S,side,N,step):
    R=pivots(S)
    def nontrivial(x):
        while x and x&-x in R:
            x^=R[x&-x]
        return bool(x)
    groups=[]
    n=len(H)//2
    for u in range(N):
        z=0
        for x in H[side*n+u:(side+1)*n:N]:
            z|=x
        groups.append(z)
    width=max(H).bit_length()
    assert sum(x.bit_count() for x in groups)==width and sum(groups)==(1<<width)-1
    masks=Counter()
    found=[]
    for F in combinations(range(N),5):
        if any(tuple(sorted((i+t)%N for i in F))<F for t in range(step,N,step)):
            continue
        V=sum(groups[i] for i in F)
        M=pivots(r&V for r in H)
        free=V^sum(M.keys())
        masks[free.bit_count()]+=1
        null=[]
        back=[(i,M[i]) for i in sorted(M,reverse=True)]
        while free:
            x=free&-free
            free-=x
            for i,row in back:
                if (row&x).bit_count()%2:x|=i
            null.append(x)
        if not any(map(nontrivial,null)):continue
        assert len(null)<=20
        words=[0]
        for z in null:words.extend([x^z for x in words])
        choices=[x for x in words if nontrivial(x)]
        v=min(choices,key=int.bit_count)
        assert all((v&r).bit_count()%2==0 for r in H)
        found.append(v.bit_count())
        print(F,'dimension',len(null),'nontrivial',len(choices),'minimum',v.bit_count())
    print('orbits',sum(masks.values()),'logical orbits of source sets',len(found),'minimum',min(found,default=None))
    return min(found,default=None)

if __name__=='__main__':
    from instance import expand,HX,HZ
    X,Z=expand(HX,'Hx'),expand(HZ,'Hz')
    for name,H,S,c in [('X',Z,X,0),('Z',X,Z,1)]:
        print(name)
        d=shorten(H,S,c,17,1)
        assert d is None or d>=40
