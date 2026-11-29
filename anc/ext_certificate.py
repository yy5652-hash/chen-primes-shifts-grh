"""Outward-rounded certificate for Theorem 1 of the paper: for log X >= 780 and every nonzero even h with -X/2 <= h <= X,
there are primes p in (X/1.01, X) with p+h a prime or a product of two distinct primes (assuming GRH).

python-flint (Arb) balls and exact rationals only; every inequality that the proof needs is an assertion. Adapted from
t1_certificate.py, published with doi:10.5281/zenodo.24653112, which is partly adapted from the scripts published with
doi:10.5281/zenodo.24650028. Every constant is recomputed here. Section numbers refer to the present paper; its Section 1.4
gives the sources. In the comments, B_0, B_1 and B* are the constants Z_0, Z_1 and Z_* of the paper.
"""
import math
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import isqrt, prod

from flint import acb, arb, ctx

if not __debug__:
    raise SystemExit("run with assertions enabled")
ctx.prec = 160
R = arb
PI = R.pi()
G = R.const_euler().exp()          # e^gamma
LOG2 = R(2).log()

# ---------------------------------------------------------------- parameters (exact decimals)
DEC = dict(a="0.1", b="0.3", t1="0.4798", t2="0.4785", t3="0.4719", eta="0.5",
           k="0.99978", beta="1.542", u0="0.74130", eps="0.00000009")
a, b, t1, t2, t3, eta, k, beta, u0, eps = (R(DEC[n]) for n in
                                         ("a", "b", "t1", "t2", "t3", "eta", "k", "beta", "u0", "eps"))
c = 1-2*b
RATIO = R(101)/100                 # the window is (x, RATIO x), and X = RATIO x
ELL = RATIO.log()
lam = ELL/2
NU = R("2.03")                     # N = NU x, L = log N
BSTAR = R("3.8895")                # upper bound for B_0 and B_1
SPAN = R("1.5")                    # upper bound for log(N/n) on the support of every majorant
BASE = R(780)                      # all frozen constants are valid for L = log(NU x) >= 780
BLOCKS, GRID, PIECES = 48, 512, 512
HEAD = (3, 5, 7, 11)
LIMIT = 10**8


def lt(x, y, name):
    """Assert x < y and print both sides."""
    assert x < y, (name, x, y)
    print(f"  [ok] {name}: {R(x).str(10)} < {R(y).str(10)}")


def e(t):
    return 3*t*(-t/2).exp()/(8*PI)


def integral(f, lo, hi):
    v = acb.integral(f, lo, hi)
    assert v.imag.contains(0) and v.real.is_finite()
    return v.real


def ball(q):
    return R(q.numerator)/q.denominator


# ---------------------------------------------------------------- 1. the exact heads (Section 5.3)
def check_head():
    X0 = u0/ball(prod(Fraction(p-2, p-1) for p in HEAD))     # the coordinate bound is the same for every head
    assert beta < X0
    total = 0
    for size in range(len(HEAD)+1):
        for head in combinations(HEAD, size):
            @cache
            def build(n, cap):
                if n == 0:
                    return Fraction(1), Fraction(1)
                p = head[n-1]
                u, l = build(n-1, cap)
                if cap < p:
                    return u, Fraction(0)
                cu, cl = build(n-1, cap//p)
                return u-cl/(p-1), max(l-cu/(p-1), Fraction(0))
            V = prod((Fraction(p-2, p-1) for p in head), start=Fraction(1))
            slackU, slackA = [], []
            divisors = sorted(prod(q) for n in range(size+1) for q in combinations(head, n))
            assert len(divisors) == 2**size
            for j, cap in enumerate(divisors):
                U, A = build(size, cap)
                if j == len(divisors)-1:
                    assert U == A == V
                    continue
                s = (k*R(divisors[j+1]).log()+beta)/X0
                assert s < 4
                if not s < 1:
                    assert s > 1 and ball(U/V) < 2*G/s
                    slackU.append(2*G/s-ball(U/V))
                if not s < 2:
                    assert s > 2 and ball(A/V) > 2*G*(s-1).log()/s
                    slackA.append(ball(A/V)-2*G*(s-1).log()/s)
                total += 1
            low = lambda v: min((float(x.lower()) for x in v), default=None)
            show = lambda v: "-" if v is None else f"{math.floor(v*10**5)/10**5:.5f}"
            print(f"  head {{{', '.join(map(str, head))}}}: {len(divisors)-1} intervals, {len(slackU)} upper checks (least slack "
                  f"{show(low(slackU))}), {len(slackA)} lower checks (least slack {show(low(slackA))})")
    assert total == sum(2**bin(i).count("1")-1 for i in range(16)) == 65
    print("  [ok] all 16 heads (subsets of {3,5,7,11}): 65 caps below the full cap, and the full caps; X0 =",
          X0.str(10), "> beta")


# ---------------------------------------------------------------- 2. primes below 10^8 (Section 5.5)
def odd_primes(limit):
    small = [p for p in range(3, isqrt(limit)+1, 2) if all(p % j for j in range(3, isqrt(p)+1, 2))]
    for lo in range(3, limit, 2**20):
        hi = min(limit, lo+2**20)
        block = bytearray([1])*((hi-lo+1)//2)
        for p in small:
            if p*p >= hi:
                break
            start = max(p*p, ((lo+p-1)//p)*p)
            if start % 2 == 0:
                start += p
            i = (start-lo)//2
            if i < len(block):
                block[i::p] = bytes((len(block)-1-i)//p+1)
        for i, hit in enumerate(block):
            if hit:
                yield lo+2*i


def check_primes():
    """X_p >= k log p for 13 <= p < 10^8, C_* (1-eps) > u0, and the tail ratio above 10^8."""
    inverse = twin = R(1)
    count = 0
    for p in odd_primes(LIMIT):
        if p > HEAD[-1]:
            assert u0*inverse > k*R(p).log()          # inverse = 1/W(p)
        inverse *= 1+1/R(p-2)
        twin *= 1-1/R(p-1)**2
        count += 1
    assert count == 5_761_454
    tail = 1-1/(R(LIMIT)-2)
    low, high = 2/G*twin*tail, 2/G*twin                  # C_* lies in [low, high]
    lt(u0, low*(1-eps), "u0 < (1-eps) C_*")
    lt(k, (1-eps)*(1-e(R(LIMIT).log()))*tail, "k < tail ratio at 10^8")
    print("  [ok] 5,761,454 odd primes below 10^8; C_* in [%s, %s]" % (low.str(12), high.str(12)))


# ---------------------------------------------------------------- 3. the weight, the zero sum and the majorant
def shc(t):
    return t.sinh()/t


@cache
def weight_constants():
    F1 = lam*shc(lam/4)**2
    mu = (lam/2).exp()*F1
    direct = (integral(lambda t, _: t/lam*(t/2).exp(), 0, lam)
              + integral(lambda t, _: (2-t/lam)*(t/2).exp(), lam, 2*lam))
    assert mu.overlaps(direct) and (mu-direct).abs_upper() < R("1e-30")
    lt(R("0.0049875"), mu, "mu")
    lt(lam, LOG2, "lam < log 2: the prime sum in the zero sum is empty")
    # B_kappa = -log pi + int_0^ELL phi dt + E1(ELL), with phi <= cc+1/ELL near 0 (Section 4.3)
    d = R(1)/10**10
    E1 = -acb(-ELL).ei().real
    check = integral(lambda t, _: (-t).exp()/t, ELL, 1)+integral(lambda t, _: (-t).exp()/t, 1, 80)
    assert 0 < E1-check < R("1e-30")
    B = []
    for kappa in (0, 1):
        cc = R(1)/4+R(kappa)/2

        def phi(t, _):
            return (-t).exp()/t-(-cc*t).exp()*(1-t/ELL)/(1-(-t).exp())
        B.append(-PI.log()+integral(phi, d, ELL)+E1+d*(cc+1/ELL))
    lt(B[0], BSTAR, "B_0 (upper bound) < B*")
    lt(B[1], BSTAR, "B_1 (upper bound) < B*")
    lt(B[0]+2*F1, R(3).log()+BSTAR, "B_0+2F(1) < log 3 + B*: zeta is covered by the bound for f=3")
    # the majorant W_h^+(n) of W(n-h), -x RATIO/2 <= h <= x RATIO (Section 7.1)
    q = RATIO.sqrt()
    Q1 = q.max((1-q/2)/(1-RATIO/2))                          # r0/r_min
    Q2 = q.max((R(1)/2)/(1-q/2))                             # r_max/r0
    D = Q2.sqrt()
    l1 = lam/(1-RATIO/2)                                     # largest half-width
    xi = D*Q1*(shc(l1/4)/shc(lam/4))**2                      # mass ratio
    A0 = Q2*(1+q)                                            # (amplitude)^2/x
    V = D*((l1-lam)/2).exp()                                 # sup of V
    Om = D*(lam/2).exp()*(1+q)                               # sup of n V(n), over x
    top = (q*q*(1+q)).max(q*l1.exp())                         # upper end of the support, over x
    low = (q-RATIO/2)*(-l1).exp()                            # lower end of the support for h = -x RATIO/2, over x
    lt(xi, R("1.00759"), "xi (mass of the majorant over the mass of W)")
    lt(V, R("1.01"), "sup of the majorant")
    lt(A0, R("2.0151"), "A_0")
    lt(Om, R("2.0176"), "sup n V(n) / x")
    lt(top, NU, "the support lies below N")
    lt((NU/low).log(), SPAN, "log(N/n) on the support")
    lt(R(1)/2, 1/l1, "1/lam' > 1/2: n V(n) has its maximum at the peak")
    return dict(mu=mu, xi=xi, A0=A0, V=V, Om=Om, width=2*l1)


# ---------------------------------------------------------------- 4. smooth counts (Section 6.5)
SMALL = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


def density_table(T, top=7):
    err = lambda t: 3*t**2*(-t/2).exp()/(8*PI)
    assert T > 30 and err(T) < R("0.001") and err(R(4)) < R("0.26")
    suffix = R(0)
    for p in (43, 41, 37, 31, 29, 23, 19, 17, 13, 11, 7, 5, 3, 2):
        suffix += R(p).log()/p
        assert suffix+(R(p)/44).log() < R("0.108")
    residue = []
    for n in (0, 2, 4, 6, 10):
        v = prod((Fraction(p*p-1, p*p) for p in SMALL[:n]), start=Fraction(1, 2))
        residue.append((ball(v), R(2)**(n-1)))
    retreat = int((6*GRID/T).upper().ceil().unique_fmpz())
    assert retreat*T >= 6*GRID
    e6 = R(-6).exp()
    D, window = [R(1)], R(GRID)
    for j in range(1, GRID*top+1):
        s = R(j)/GRID
        best = D[-1]
        for main, error in residue:
            best = best.min(main+error*(-s*T).exp())
        oldest = D[max(0, j-GRID)]
        best = best.min((window/GRID+(R("0.37")*oldest+D[max(0, j-retreat)]+e6)/T)/s)
        upper = best.upper()
        D.append(upper if upper < D[-1] else D[-1])
        window += D[-1]-oldest
    return D


def density_at(table, s):
    j = max(0, int((s*GRID).lower().floor().unique_fmpz()))
    return table[j]


# ---------------------------------------------------------------- 5. frozen constants
def delay(s, j):
    end = s-4

    def f(x, flag):
        logs = ((s-1)/(3+x)).log(analytic=flag)
        if j:
            logs += (1+end-x).log(analytic=flag)
        return (1+x).log(analytic=flag)*logs/(2+x)
    return integral(f, 0, end)


def triple(deriv):
    """H(1) or H'(1)."""
    def f(u, flag):
        x = 1-u
        lg = ((x-b)/b).log(analytic=flag)
        return 2*((1/(x*(x-b))-lg/x**2) if deriv else lg/x)/u
    return integral(f, a, b)+R(2)/3*integral(f, b, c)


def pair_mass(tq, weight):
    """int over u >= a, v >= b, u+v < t of w(u)/(uv); w = 1 for u < b and w = weight for u >= b. t is an exact fraction."""
    aq, bq = Fraction(DEC["a"]), Fraction(DEC["b"])
    t = ball(tq)
    if tq <= aq+bq:
        return R(0)

    def f(u, flag):
        return ((t-u)/b).log(analytic=flag)/u
    if tq <= 2*bq:
        return integral(f, a, t-b)
    return integral(f, a, b)+weight*integral(f, b, t-b)


def q_grh(T):
    # Returns q_G_plus(X) at T = log X, where q_G_plus(X) = q_G(X) + 237.934/(sqrt(X) log X) and q_G is the
    # function in Bordignon-Starichkova, arXiv:2211.08844v1, Lemma 3. Only the negative term of q_G is
    # dropped, so q_G <= q_G_plus. Every summand below is nonincreasing for T > 5, so one check at the
    # smallest argument covers all larger ones.
    powers = ("0.165", "12.683", "254.980", "2607.854", "11605.056")
    main = sum(R(v)/T**i for i, v in enumerate(powers))
    return main+(-T/4).exp()*(R("1.314")*T+R("0.092")*T.log()
                              + R("60.883")+(R("8.250")*T.log()+R("939.260"))/T)


@cache
def fixed():
    print("range conditions and constants (L >= 780):")
    z, y = a*BASE, b*BASE                                # log z and log y at L = 780
    assert 0 < a < b < c < 1-b
    assert Fraction(DEC["a"]) == Fraction(1, 10) and Fraction(DEC["a"])+3*Fraction(DEC["b"]) == 1   # z y^3 = N
    lt(R(LIMIT).log(), z, "log z > log 10^8")
    lt(R(1)/12, a, "a > 1/12: at most 5 primes >= z divide d < sqrt N")
    lt(R(1)/4, b, "b > 1/4: at most 1 prime >= y divides m < sqrt N")
    for t in (t1, t2, t3):
        lt(R(10**9).log(), (t*BASE-beta)/k, "log H_i > log 10^9")
        lt(t/k, R(1)/2, "log H_i < L/2")
    assert 4 < t1/a < 6 and 1 < t3/b < 3
    te = t2+(1-k)*a
    assert 4 < te/a < 6 and 1 < (te-b)/a < 3 and t2-b > a
    lt(e(z), eps, "e(log z) < eps")
    lt((-z).exp(), eps, "1/z < eps")
    lt(1-eps, 1-e(z), "lower Mertens bound at z")
    lt((1+e(z))/(1-1/(z.exp()-2)), 1+eps, "upper Mertens bound at z")
    lt((1+1/(z.exp()-2))**10, 1+eps, "primes >= z dividing h")
    lt(RATIO, NU, "|h| <= X = 1.01 x < N")
    # the triple density near 1
    lt(3*b, 1-SPAN/BASE, "3b < 1 - 1.5/L")
    lt(((1-a-b)/b).log(), 1, "log((1-a-b)/b) < 1 (g'' < 0)")
    # Bordignon-Starichkova Lemma 3 with X2 = y/2
    X2 = y-LOG2
    lt(R(4*10**18).log(), X2, "log(y/2) > log(4e18)")
    lt(q_grh(X2), R("0.64"), "q_G_plus(y/2) < 0.64")
    lt((1-a-b)/6*BASE+eta.log(), X2/2, "R_j <= sqrt(y/2) at L=780")
    lt((1-a-b)/6, b/2, "R_j <= sqrt(y/2), slope in L")
    lt(7, eta*(b*BASE/6).exp(), "R_j >= 7")
    lt(2, R("0.01")*2*(y/2).exp()*y, "deleted prime: 2 <= 0.01 phi(r) sqrt(Y) log Y")
    # constants
    wt = weight_constants()
    mu, xi = wt["mu"], wt["xi"]
    kappa1 = R(2)/3*R(2).zeta()*R(3).zeta()/R(6).zeta()
    lt(kappa1, R("1.2958"), "kappa_1")
    s1, s2 = t1/a, te/a
    first = 2*G/t1*((s1-1).log()+delay(s1, 0))
    half = G/te*(((s2-1)*b/(te-b)).log()+delay(s2, 1))+2*eps*G/(te-b)
    O = (1-eps)*first-half
    H1, dH1 = triple(False), triple(True)
    C2 = 1/b**3
    cP = (1+eps)**2*G/(2*t3)
    slope = O-cP*H1*xi
    lt(0, slope, "limit O - (1+eps)^2 G xi H(1)/(2 t3)")
    lt(C2*SPAN/BASE, dH1, "H'(w) > 0 for 1-1.5/L <= w <= 1, so H(w) <= H(1)")
    mq, mr = (c/a).log()+2*e(z), ((1-a-b)/b).log()+2*e(y)
    # smooth counts
    table = density_table(z)
    tau = lambda t: (t-beta/BASE)/k
    d1 = density_at(table, tau(t1)/a)
    d2 = R(0)
    for i in range(PIECES):
        lo, hi = a+(b-a)*i/PIECES, a+(b-a)*(i+1)/PIECES
        d2 += ((hi/lo).log()+2*e(z))*density_at(table, (tau(t2)-hi)/a)
    # blocks
    aq, bq = Fraction(DEC["a"]), Fraction(DEC["b"])
    edgeq = [aq+bq+(1-aq-2*bq)*j/BLOCKS for j in range(BLOCKS+1)]
    edge = [ball(t) for t in edgeq]
    Delta = ball((1-aq-2*bq)/BLOCKS)
    lt(Delta/b, 1, "one block: log((b+Delta)/b) < 1")
    add = 2*e(y)*mq+2*e(z)
    P2 = [pair_mass(t, R(8)/9) for t in edgeq]
    P1 = [pair_mass(t, R(2)/3) for t in edgeq]
    rows = []
    for j in range(1, BLOCKS+1):
        A2, A1 = P2[j]-P2[j-1]+add, P1[j]-P1[j-1]+add
        low = b.max(1-edge[j]-SPAN/BASE)
        B2 = (1+(Delta+wt["width"]/BASE)/low).log()+2*e(y)
        assert A2 > 0 and B2 > 0 and A1 > 0
        rows.append((edge[j-1], edge[j], (A2*B2).sqrt(), A1))
    # tail: every loss except the two main terms decreases for L >= 780 (Section 9)
    for t in (t1, t2):
        lt(beta/k, BSTAR, "beta/k < B*")
        lt(2, (R(1)/2-t/k)*BASE, "E_A decreases: degree 2")
    lt(2, (R(1)/2-t3/k)*BASE, "top large-sieve term: degree 2")
    lt(4, b/2*BASE, "middle large-sieve term: degree 4")
    lt(4, (a+b)/2*BASE, "middle large-sieve term: degree 4 (n side)")
    lt(3, (b/6-Delta/2)*BASE, "1/R_j term: degree 3")
    lt(4, b/6*BASE, "small conductors: degree 4")
    lt(3, a*BASE, "centering: degree 3")
    lt(2, a/2*BASE, "prime measures: degree 2")
    lt(3, BASE/2, "prime powers: degree 3")
    names = dict(O=O, H1=H1, dH1=dH1, mu=mu, xi=xi, A0=wt["A0"], V=wt["V"], Om=wt["Om"], width=wt["width"], mq=mq, mr=mr, d1=d1, d2=d2,
                 sumAB=sum((r[2] for r in rows), R(0)), slope=slope)
    for n, v in names.items():
        print("   ", n, "=", v.str(16))
    return dict(names, C2=C2, cP=cP, kappa1=kappa1, rows=rows, Delta=Delta)


# ---------------------------------------------------------------- 6. the budget K(L)
def budget(L):
    L = R(L)
    assert L >= BASE
    F = fixed()
    mu, rows = F["mu"], F["rows"]
    xh = NU.sqrt()*(-L/2).exp()                          # x^{-1/2}
    main = F["cP"]*F["H1"]*F["xi"]
    measure = F["cP"]*F["Om"]/mu*L*(4*e(b*L)*F["mq"]*F["mr"]+2*e(a*L)*F["mr"]**2)
    EA = R(0)
    for t, d in ((t1, F["d1"]), (t2, F["d2"]/2)):
        lh = (t*L-beta)/k
        EA += L/(u0*mu)*d*lh.exp()*xh*(lh+BSTAR+(lh+1)*xh)
    h3 = ((t3*L-beta)/k-L/2).exp()
    amp = (NU*F["A0"]).sqrt()
    top = mid = inv = small = R(0)
    for lo, hi, ab, A1 in rows:
        top += amp*ab*2*F["kappa1"]*h3
        mid += amp*ab*R("0.55")*L*(1+L/2)*((-(1-hi)*L/2).exp()+(-lo*L/2).exp())
        inv += amp*ab*R("0.55")*L*((F["Delta"]/2-(1-hi)/6)*L).exp()/eta
        small += NU*F["V"]*R("0.55")*R("1.29")/3*L**2*eta**2*(1-lo)*A1*(-(1-hi)*L/6).exp()
    pre = L**2/(4*u0*mu)
    center = pre*R("16.5")*F["V"]*NU*L*(-a*L).exp()
    elementary = NU*L**2/(u0*mu)*(2*(-a*L).exp()+L/LOG2*(-L/2).exp())
    parts = dict(main=main, measure=measure, E_A=EA, top=pre*top, mid=pre*mid, inv=pre*inv,
                 small=pre*small, center=center, elementary=elementary)
    return F["O"]-sum(parts.values(), R(0)), parts


def main():
    print("heads:")
    check_head()
    fixed()
    shift = (NU/RATIO).log()                             # L = log X + shift, X = RATIO x
    print("margins K(L), L = log X + log(2.03/1.01):")
    for lx in (780, 790, 800, 900, 1000, 2000, 10000):
        v, parts = budget(R(lx)+shift)
        print("  log X =", lx, " K =", v.str(12), {n: q.str(6, radius=False) for n, q in parts.items()})
    v = budget(780+shift)[0]
    lt(R("0.0208"), v, "K at log X = 780")
    # count >= K u0 mu S_h x/L^2, and S(h) <= (1+eps) S_z(h) (Section 9)
    const = v*u0*weight_constants()["mu"]/RATIO*(780/(780+shift))**2/(1+eps)
    lt(R("0.000077"), const, "count constant, in units of S(h) X/(log X)^2")
    print("primes below 10^8:")
    check_primes()
    print("ALL CHECKS PASSED: certified for every real X with log X >= 780 and every nonzero even h with -X/2 <= h <= X, "
          "assuming GRH and the written proof")


if __name__ == "__main__":
    main()
