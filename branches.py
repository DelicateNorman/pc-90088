"""Exercise the high-occupancy matchers on real logicals, not exclusions.
Run audit.py first. A separate main asks for the first completion of ANY
weight. Verify its claimed weight, syndrome and rank directly."""
from pathlib import Path
import subprocess as sp
from tempfile import TemporaryDirectory
from hashlib import sha256
from instance import DIGEST,HX,HZ,expand,rank_low


def exercise(program,cases,exe):
    code=Path(program+'.cpp').read_text().split('int main(')[0]
    code+='''int main(int argc,char**argv){
 check(argc==2);
 int s=stoi(argv[1]),f=1545;
 schedule();readinput();
 cut=612;
 System y(f);
'''
    if program=='last':
        code+='''
 if(s==8||s==9){
    for(auto &j:jobs[f])if(j[0]==s)y.heavy(j);
 }
 if(s==10){
    erase_if(jobs[f],[](const Job&j){return j[0]!=10;});
    y.ten();
 }
 if(s==11)y.eleven();
 if(s==13){
    erase_if(jobs[f],[](const Job&j){return j[0]!=13;});
    y.finalsets();
 }
'''
    else:
        code+=' check(s==12);y.twelve();\n'
    code+=' return 0;\n}\n'
    sp.run(['g++','-std=c++20','-O3','-march=native','-fopenmp','-x','c++','-','-o',exe],
           input=code.encode(),check=True)
    H,S=expand(HZ,'Hz'),expand(HX,'Hx')
    for n in cases:
        result=sp.run([exe,str(n)],input=Path('X.dat').read_bytes(),stdout=sp.PIPE)
        assert result.returncode==2
        head,raw=result.stdout.decode().strip().split(':')
        w=int(head.split()[1])
        assert head==f'HIT {w} F 1545 s {max(n,10)}'
        q=list(map(int,raw.split()))
        assert len(set(q))==len(q)==w and min(q)>=0 and max(q)<612
        x=sum(1<<i for i in q)
        assert not any((x&r).bit_count()%2 for r in H)
        assert rank_low(S+[x])==306
        print('test',n,'weight',w,'X logical verified',*sorted(q),flush=True)


if __name__=='__main__':
    for stem in ('schedule','quads','X'):
        assert sha256(Path(stem+'.dat').read_bytes()).hexdigest()==DIGEST[stem]
    with TemporaryDirectory() as d:
        exe=str(Path(d).resolve()/'test')
        exercise('last',[8,9,10,11,13],exe)
        exercise('twelve',[12],exe)
