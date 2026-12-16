"""Verify that common input/coverage mistakes do not pass."""
from instance import expand, HX, HZ, extract, dual, WITNESS, verify, witness, SECOND
from coverage import read, audit12, audit_high


def rejected(fn, *args):
    try:
        fn(*args)
    except (AssertionError, ValueError):
        return
    raise RuntimeError('accepted a damaged control')


def checks():
    X, Z = expand(HX, 'Hx'), expand(HZ, 'Hz')
    for wrong in [WITNESS[:-1], WITNESS[1:]+[WITNESS[-1]], WITNESS[1:]+[0]]:
        rejected(witness, X, Z, wrong)
    rejected(witness, Z, X, SECOND)
    tags = dual(X, Z)
    for i in range(5):
        groups = extract(X, tags, 1)
        bad = list(groups[0][0])
        bad[i] ^= 1
        groups[0][0] = tuple(bad)
        rejected(verify, X, Z, groups, tags, 1)
    rejected(verify, X, Z, extract(X, [tags[0]]*2, 1), [tags[0]]*2, 1)
    print('Rejected 4 invalid witness tests, 5 damaged edge fields and dependent tags.')
    a=read('quads.dat')
    for f in a:
        a[f]={r for r in a[f] if not r[0] or all(i>3 for i in r[1:])}
    rejected(audit12,a)
    b=read('schedule.dat')
    for f in b:
        b[f]={r for r in b[f] if r[0]!=13}
    rejected(audit_high,b)
    print('Rejected damaged size-12 and missing size-13 schedules.')


if __name__=='__main__':
    checks()
