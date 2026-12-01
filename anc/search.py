"""Offline, separable level search. Witnesses are always checked by check.py."""
import argparse
import contextlib
import io
import json
from fractions import Fraction
import check as c


def search(profile):
    c.configure(profile)
    L = c.BASE if c.moving else c.BASE+(c.NU/c.RATIO).log()
    best = [None]*(len(c.edges)+2)
    def evaluate(values):
        c.levelq = values[1:-1]
        c.levels = list(map(c.ball,c.levelq))
        c.t1,c.t3 = map(c.ball,(values[0],values[-1]))
        c.fixed.cache_clear()
        K,parts = c.budget(L)
        F = c.fixed()
        scores = []
        for (t,d),main in zip(F["ordinary"],F["main_terms"],strict=True):
            scores.append(main-c.ordinary_error(t,d,L))
        scores.append(K-sum(scores))
        for i,(v,score) in enumerate(zip(values,scores,strict=True)):
            if best[i] is None or score > best[i][1]:
                best[i] = (v,score)
    with contextlib.redirect_stdout(io.StringIO()):
        for n in range(455,489):
            evaluate([Fraction(n,1000)]*len(best))
        for delta in (10000,100000):
            center = [item[0] for item in best]
            for i in range(-8,9):
                evaluate([v+Fraction(i,delta) for v in center])
        values = [item[0] for item in best]
        evaluate(values)
        K,_ = c.budget(L)
        C = c.count_bound(K,L)
    def fmt(v):
        ticks = v*100000
        assert ticks.denominator == 1
        return f'{ticks.numerator//100000}.{ticks.numerator%100000:05d}'
    print(json.dumps(dict(base=profile['base'],start=profile['start'],ratio=profile['ratio'],
                          t1=fmt(values[0]),levels=list(map(fmt,values[1:-1])),t3=fmt(values[-1]),
                          K=K.str(9),coefficient=C.str(9))),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('profile')
    parser.add_argument('bases',nargs='+',type=int)
    parser.add_argument('--shape',default='1')
    args=parser.parse_args()
    for base in args.bases:
        search(dict(c.CONFIG['profiles'][args.profile],base=base,shape=args.shape))
