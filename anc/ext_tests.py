"""NUMERICAL tests of lemmas in the paper. The proof does not use them. Imports nothing from the certificate.
Parts are adapted from t1_tests.py, published with doi:10.5281/zenodo.24653112."""
import math
import random
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
from math import gcd, log, prod, sqrt

import numpy as np
from flint import acb, ctx, dirichlet_char
from scipy.integrate import quad

ctx.prec = 80
BK = {}


def consts(ell):
    """B_0, B_1 from the time-domain formula, in ordinary floating point, and F(1)."""
    from scipy.special import exp1
    lam = ell/2
    out = []
    for kap in (0, 1):
        c = .25+kap/2
        g = lambda t: math.exp(-t)/t-math.exp(-c*t)*(1-t/ell)/(-math.expm1(-t))
        out.append(-math.log(math.pi)+quad(g, 1e-7, ell)[0]+exp1(ell))
    return out[0], out[1], lam*(math.sinh(lam/4)/(lam/4))**2


def zeros(chi, T, step=0.02):
    Z = lambda t: float(chi.hardy_z(acb(t)).real)
    out, t, zt = [], -T+1e-7, Z(-T+1e-7)
    while t < T:
        s = t+step
        zs = Z(s)
        if zt*zs < 0:
            lo, hi, zl = t, s, zt
            for _ in range(40):
                mid = (lo+hi)/2
                zm = Z(mid)
                if zl*zm <= 0:
                    hi = mid
                else:
                    lo, zl = mid, zm
            out.append((lo+hi)/2)
        t, zt = s, zs
    return out


def test_zero_sum():
    print("Exact sum over zeros (Section 4.3) for a narrow tent, against zeros; the tail uses the mean zero density:")
    zz = [float(z.imag) for z in acb.zeta_zeros(1, 4000)]
    data = [("zeta", 1, 0, sorted(zz+[-g for g in zz]), zz[-1]+1e-9, True)]
    for q, n, T in ((3, 2, 400), (5, 4, 400), (7, 2, 400), (13, 2, 300)):
        chi = dirichlet_char(q, n)
        assert chi.is_primitive()
        data.append((f"mod {q} no. {n}", q, int(chi.parity()), zeros(chi, T), T, False))
    for ell in (math.log(1.01), 0.1, 0.5):
        lam = ell/2
        B0, B1, F1 = consts(ell)
        K = lambda g: lam*(math.sin(lam*g/2)/(lam*g/2))**2
        for name, f, kap, z, T, isz in data:
            dens = lambda g: K(g)*log(f*g/(2*math.pi))/math.pi
            P = 2*math.pi/lam
            edges = [T]+[T+P*i for i in range(1, 200)]
            tail = sum(quad(dens, u, v, limit=200)[0] for u, v in zip(edges, edges[1:]))
            E = edges[-1]
            tail += 2/(lam*math.pi)*(log(f*E/(2*math.pi))+1)/E
            got = sum(map(K, z))+tail
            want = log(f)+(B1 if kap else B0)+(2*F1 if isz else 0)
            allow = 3*K(T)+2*lam*0.5+1e-3 if not isz else 2e-3+2*K(T)
            print(f"  ell={ell:.5f} {name}: sum+tail {got:.5f}, formula {want:.5f}, difference {got-want:+.1e} (allowed {allow:.1e})")
            assert abs(got-want) < allow


def test_progressions():
    print("Class -h mod d (Section 4.4), ratio 1.01, gcd(d, 2h) = 1, d < 300:")
    LIM = 25_000_000
    s = np.ones(LIM, dtype=bool)
    s[:2] = False
    for i in range(2, int(LIM**.5)+1):
        if s[i]:
            s[i*i::i] = False
    P = np.nonzero(s)[0]
    ell = math.log(1.01)
    lam = ell/2
    _, _, F1 = consts(ell)
    mu = math.exp(lam/2)*F1
    worst = 0
    for x in (1e5+.5, 1e6+.5, 2e7+.5):
        v = P[(P > x) & (P < 1.01*x)]
        w = np.log(v)*np.maximum(0, 1-np.abs(np.log(v/x)-lam)/lam)*(v/x)**-.5
        pp = [(p**j, log(p)) for p in P[:700].tolist() for j in range(2, 26) if x < p**j < 1.01*x]
        for h in (2, -2, 4, 30, -30, 210, -2310, 10006):
            for d in range(3, 300, 2):
                if gcd(d, h) > 1 or any(d % (p*p) == 0 for p in (3, 5, 7, 11, 13, 17)):
                    continue
                phi = sum(gcd(j, d) == 1 for j in range(d))
                got = w[(v+h) % d == 0].sum()
                for q, lg in pp:
                    if (q+h) % d == 0:
                        got += lg*max(0, 1-abs(log(q/x)-lam)/lam)*(q/x)**-.5
                worst = max(worst, abs(got-mu*x/phi)/(sqrt(x)*(log(d)+3.8895)+log(d)+1))
    print("  largest |error|/bound:", round(float(worst), 4))
    assert worst < 1


def factor(n):
    out, p = [], 2
    while p*p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    return out+([n] if n > 1 else [])


def test_pointwise_and_transfer():
    print("Pointwise inequality (Section 6.1) and transfer inequality (Section 6.2), ratios 1.01 and 1.3:")
    rnd = random.Random(11)
    tested = eq = 0
    for c in (1.01, 1.3):
        ell = log(c)
        lam = ell/2
        for x in (3000.5, 20000.5, 60000.5):
            for h in (2, -2, 6, -30, 2310, int(x/2)//2*2, -(int(c*x/2)//2*2), int(c*x)//2*2):
                if not -c*x/2 <= h <= c*x:
                    continue
                N = 2.03*x if c == 1.01 else (c+c)*1.02*x
                for z in (3, 5, 7, 11):
                    y = (N/z)**(1/3)*1.0000001
                    if y < z:
                        continue
                    L = log(N)
                    S = S0 = Pc = Q = Rr = 0.0
                    for v in range(int(x)+1, int(c*x)+1):
                        fv = factor(v)
                        if len(set(fv)) != 1 or not x < v < c*x:
                            continue
                        m_ = log(fv[0])/L*max(0, 1-abs(log(v/x)-lam)/lam)*(v/x)**-.5
                        n = v+h
                        assert 0 < n < N
                        fs = factor(n)
                        prime = len(fv) == 1
                        kn = len({p for p in fs if z <= p < y and h % p})
                        rough = all(p >= z or p == 2 or h % p == 0 for p in fs)
                        if rough:
                            S0 += m_*(1-kn/2)
                        if not prime:
                            Pc += m_
                            continue
                        assert gcd(n, h) == 1 and n % 2 and n > 1      # a prime p > x never divides h
                        sqf = len(set(fs)) == len(fs)
                        tr = Fraction(0)
                        if len(fs) == 3:
                            for q, r, s in set(permutations(fs)):
                                if q >= z and r >= y and s >= y:
                                    tr += 1 if q < y else Fraction(2, 3)
                        if rough:
                            right = int(sqf and len(fs) <= 2)+int(not sqf)+tr/4
                            assert 1-Fraction(kn, 2) <= right, (n, z, y)
                            tested += 1
                            eq += 1-Fraction(kn, 2) == right
                            if sqf and len(fs) <= 2:
                                S += m_
                            if not sqf:
                                Q += m_
                        Rr += m_*float(tr)
                    assert S >= S0-Pc-Q-Rr/4-1e-9
    print(f"  {tested} rough n = p+h with p prime, {eq} equalities; no violation; the transfer inequality holds in every case")


G = math.exp(0.5772156649015329)


def Fs(s):
    if s <= 3:
        return 2*G/s
    return 2*G/s*(1+quad(lambda v: log(1+v)/(2+v), 0, s-3)[0])


def fs_(s):
    return 0.0 if s <= 2 else 2*G*log(s-1)/s


def test_sieve():
    print("Sieve polynomials (Section 5.1) with deleted primes, brute force:")
    rnd = random.Random(3)
    allp = [3, 5, 7, 11, 13, 17, 19, 23]
    for deleted in [(), (3,), (5, 7), (3, 5, 7, 11), (11, 19), (3, 13, 23)]:
        P = [p for p in allp if p not in deleted]

        @cache
        def build(n, cap):
            if n == 0:
                return ((1, 1),), ((1, 1),)
            p = P[n-1]
            U, A = build(n-1, cap)
            if p > cap:
                return U, ()
            u, a_ = build(n-1, cap//p)
            cand = A+tuple((d*p, -s) for d, s in u)
            mean = sum(Fraction(s, prod(q-1 for q in P if d % q == 0)) for d, s in cand)
            return U+tuple((d*p, -s) for d, s in a_), cand if mean > 0 else ()
        pats = [prod(c) for r in range(len(P)+1) for c in combinations(P, r)]
        for cap in sorted(set(pats) | {q-1 for q in pats if q > 1})[::6]+[pats[-1]]:
            U, A = build(len(P), cap)
            for poly in (U, A):
                assert len({d for d, _ in poly}) == len(poly) and all(abs(s) == 1 and d <= cap for d, s in poly)
            for n in pats:
                J = int(n == 1)
                assert sum(s for d, s in A if n % d == 0) <= J <= sum(s for d, s in U if n % d == 0)
    print("  A <= J <= U, coefficients and support: no violation")
    print("Expectation comparison (Section 5.4) with deleted primes, floating point, cutoffs 300 and 1000:")
    k, beta, u0 = .99978, 1.542, .7413
    cnt, closest = 0, 9.0
    for Xp in (300, 1000):
        ps = [p for p in range(3, Xp) if all(p % j for j in range(2, int(sqrt(p))+1))]
        full = prod(1-1/(p-1) for p in ps)
        # the least final coordinate Lam that satisfies both parts of the hypothesis (full products over all odd primes)
        Lam, W = u0/full, 1.0
        for p in ps:
            if p >= 13:
                Lam = max(Lam, k*log(p)*W/full)          # Lam*full/W >= k log p
            W *= 1-1/(p-1)
        for trial in range(14):
            dele = set() if trial == 0 else set(rnd.sample(ps[:8], rnd.randint(1, 5))) | set(rnd.sample(ps, 3)) if trial < 12 else set(ps[:4])
            P = [p for p in ps if p not in dele]
            V = prod(1-1/(p-1) for p in P)

            @cache
            def build(n, cap):
                if n == 0:
                    return 1.0, 1.0
                p = P[n-1]
                u, l = build(n-1, cap)
                if cap < p:
                    return u, 0.0
                cu, cl = build(n-1, cap//p)
                return u-cl/(p-1), max(l-cu/(p-1), 0.0)
            for B in [x/10 for x in range(0, 320, 3)]:
                T = k*B+beta
                if T/Lam > 3.99:
                    continue
                U, A = build(len(P), int(math.exp(B)))
                if T >= Lam:
                    closest = min(closest, Fs(T/Lam)-U/V)
                    assert U/V <= Fs(T/Lam)+1e-12
                if T > 2*Lam:
                    closest = min(closest, A/V-fs_(T/Lam))
                assert A/V >= fs_(T/Lam)-1e-12
                cnt += 1
        print(f"  cutoff {Xp}: least admissible final coordinate {Lam:.5f} (log of the cutoff: {log(Xp):.5f})")
    print(f"  {cnt} pairs (deleted set, budget): no violation, smallest slack {closest:.4f}")


if __name__ == "__main__":
    test_sieve()
    test_pointwise_and_transfer()
    test_progressions()
    test_zero_sum()
    print("ALL NUMERICAL TESTS PASSED")
