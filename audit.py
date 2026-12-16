"""Input, coverage, counters and transcript checks. Exclusion needs replay."""
from collections import Counter
from itertools import combinations as C
from math import comb
from pathlib import Path
from hashlib import sha256

import coverage as cov
from controls import checks, rejected
from instance import DIGEST, inputs


def profiles(n, budget=39, cap=39):
    if n==0:
        yield ()
        return
    for i in range(3,min(cap,budget-3*(n-1))+1):
        for p in profiles(n-1,budget-i,i):
            yield (i,)+p


def degrees():
    for s in range(5,14):
        count=0
        for p in profiles(s):
            count+=1
            q=p[4:]
            if s==5:
                assert q[0]<=7
            if s==6:
                assert q[0]<=7 and q[1]<=6
            if s==7:
                assert q[0]<=7 and (q[1]<=5 or (q[1]==6 and q[2]==3))
            if s==8:
                assert any(q[i]+q[j]<=9 and max(q[k] for k in range(4) if k not in (i,j))<=5
                           for i,j in C(range(4),2))
            if s==9:
                assert q[0]<=4 or (q[0]==5 and q[2]<=4 and q[3:]==(3,3))
            if s>=10:
                h=sum(i>=4 for i in p)
                assert h<=39-3*s
                if h>=5:
                    assert sum(i>=5 for i in p)<=39-3*s-h
                else:
                    assert all(i==3 for i in q)
        print('size',s,'profiles',count)
    assert all(max(sum(x<6 for x in a),sum(x>=6 for x in a))>=3 for a in C(range(13),5))


def dimensions(name, rows):
    a,b,c,d,e=48,180,720,3720,15840
    B=a+b
    C5=B+c
    C6=C5+d
    C7=C6+e
    p=comb(13,2)
    if name=='first':
        return {
            5:(0,13*C7),
            6:(13*C7,13*C6),
            7:(0,p*(C5*C5+2*d*a)),
            8:(p*C5*C5,p*(2*d*a+2*c*B+B*B)),
            9:(p*B*B,comb(13,3)*(a**3+3*b*a*a)+(comb(6,3)+comb(7,3))*B**3)
        }
    if name=='twelve':
        return {12:tuple(sum(r[0]==t for r in rows)*a**4 for t in (0,1))}
    assert name=='last'
    c=Counter(r[0] for r in rows)
    all3=comb(13,3)*a**3
    q10=sum(b**n*a**(3-n) for t,n,*_ in rows if t==10)
    q11=sum(b**n*a**(4-n) for t,n,*_ in rows if t==11)
    return {
        10:(all3+(c[8]+c[9])*b**3,q10+c[8]*comb(9,2)*b*a*a+c[9]*8*b*b*a),
        11:(all3+c[1]*comb(12,2)*b*a*a,q11),
        12:(c[12]*a**4,c[12]*a**4),
        13:(c[13]*a**4,c[13]*a**5)
    }


DONE={'first':'DONE 5-9','last':'DONE 10-13','twelve':'DONE 12'}


def parse(lines, program, dims, null, complete=True):
    if complete:
        assert lines[-1]==DONE[program]
        lines=lines[:-1]
    out={}
    for line in lines:
        f,k,s,i,p,m,n,b=map(int,line.split())
        assert f in dims and k==null[f] and (f,s) not in out
        assert s in dims[f] and (i,p)==dims[f][s]
        assert m>=0 and m*(2**k)==n and 0<=b<=n and (p or not m)
        out[f,s]=(i,p,m,n,b)
    if complete:
        assert set(out)=={(f,s) for f in dims for s in dims[f]}
    return out


def sizes():
    jobs=cov.read('schedule.dat')
    quads=cov.read('quads.dat')
    return {pr:{f:dimensions(pr,v) for f,v in (quads if pr=='twelve' else jobs).items()}
            for pr in DONE}

def report(program, side, rows):
    print(program, side, 's inserts probes matches completions boundary40')
    for size in sorted(set(s for f,s in rows)):
        print(size, *map(sum,zip(*(t for (f,s),t in rows.items() if s==size))))
    print('total',*map(sum,zip(*rows.values())))


def prepare():
    import schedule, quads
    nulls=inputs(write=True)
    schedule.write()
    quads.write()
    for stem in ['X','Z','schedule','quads']:
        assert sha256(Path(stem+'.dat').read_bytes()).hexdigest()==DIGEST[stem]
    degrees()
    cov.audit12(cov.read('quads.dat'))
    cov.audit_high(cov.read('schedule.dat'))
    return sizes(),nulls


def reference(program, side, dim, null):
    path=Path('logs')/(program+side+'.txt')
    return parse(path.read_text().splitlines(),program,dim,null)


if __name__=='__main__':
    dims, nulls=prepare()
    checks()
    for name,dim in dims.items():
        for side,null in nulls.items():
            rows=reference(name,side,dim,null)
            report(name,side,rows)
            lines=(Path('logs')/(name+side+'.txt')).read_text().splitlines()
            for bad in (lines[:-1], lines[1:], lines[1:2]+lines[1:],
                        ['HIT']+lines[1:], [lines[0]+' 0']+lines[1:]):
                rejected(parse,bad,name,dim,null)
    print('Rejected 30 damaged log cases. Structural audit only: replay.py recomputes exclusion.')
