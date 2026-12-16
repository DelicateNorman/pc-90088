"""Replay one or both sectors. Assumes a writable checkout, Python 3.10+."""
import argparse
import os
from hashlib import sha256
from pathlib import Path
import subprocess as sp
from tempfile import TemporaryDirectory

from audit import DONE, prepare, parse, report, reference
from instance import DIGEST, HX, HZ, SECOND, WITNESS, expand, shift, witness


def check_support(text, case):
    head, rest = text.strip().splitlines()[-1].split(':')
    assert head == f'HIT 40 F {case} s {8 if case==1121 else 9}'
    qs=list(map(int, rest.split()))
    witness(expand(HX,'Hx'),expand(HZ,'Hz'),qs)
    if case==1121:
        assert set(qs)==set(SECOND)
    print(head+':',*qs)
    print('Weight 40 Z support verified; translates of GH-146 giving this support:',
          [j for j in range(17) if {shift(q,j) for q in WITNESS}==set(qs)])


def compile_cpp(name,exe,control):
    flags=['-std=c++20','-fopenmp','-march=native','-Wall','-Wextra']
    if control:
        flags+=['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']
    else:
        flags+=['-O3']
    sp.run(['g++',*flags,name+'.cpp','-o',exe],check=True)


def raw_input(side):
    raw=Path(side+'.dat').read_bytes()
    assert sha256(raw).hexdigest()==DIGEST[side]
    return raw


def controls(exe):
    compile_cpp('first',exe,True)
    for case in (1121,1553):
        r=sp.run([exe,str(case),'40'],input=raw_input('Z'),stdout=sp.PIPE)
        assert r.returncode==2
        check_support(r.stdout.decode(),case)
    print('Both positive controls passed.')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--program',choices=list(DONE))
    p.add_argument('--sector',choices=['X','Z'])
    group=p.add_mutually_exclusive_group()
    group.add_argument('--control',action='store_true')
    group.add_argument('--alternate',action='store_true')
    args=p.parse_args()
    if args.control and (args.program or args.sector):
        p.error('the control selects its own program and sector')
    os.environ.setdefault('OMP_NUM_THREADS','1')
    dims,nulls=prepare()
    if args.alternate:
        import alternate
        for name,marker in [('first',' void low(){'),('last',' void triples('),('twelve',' void twelve(){')]:
            alternate.transform(name,marker)
    with TemporaryDirectory() as tmp:
        exe=str(Path(tmp).resolve()/'search')
        if args.control:
            controls(exe)
            return
        for prog in ([args.program] if args.program else DONE):
            name=('alt_' if args.alternate else '')+prog
            compile_cpp(name,exe,False)
            for side in args.sector or 'XZ':
                for x in ['schedule','quads']:
                    assert sha256(Path(x+'.dat').read_bytes()).hexdigest()==DIGEST[x]
                expect=reference(prog,side,dims[prog],nulls[side])
                print('Running',name,side,flush=True)
                r=sp.run([exe],input=raw_input(side),stdout=sp.PIPE)
                if r.returncode:
                    print(r.stdout.decode()[-2048:])
                    r.check_returncode()
                rows=parse(r.stdout.decode().splitlines(),prog,dims[prog],nulls[side])
                assert rows==expect
                report(name,side,rows)
                print(name,side,len(rows),'records matched',flush=True)
    if not (args.program or args.sector):
        print('Both sectors exclude all weights below 40.')


if __name__=='__main__':
    main()
