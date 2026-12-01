"""Version 2 certificate. Adapted from Yi Yu's ext_certificate.py (MIT, see LICENSE).
Run with python -B check.py. Section 12 of main.tex gives the proof.
"""
import argparse
import contextlib
import io
import sys
import json
from pathlib import Path
import math
from fractions import Fraction
from functools import cache, reduce
from importlib.metadata import version
from itertools import combinations
from math import isqrt, prod

from flint import acb, arb, ctx

if not __debug__:
    raise SystemExit("run with assertions enabled")
CONFIG = json.loads(Path(__file__).with_name("parameters.json").read_text())
DEC = CONFIG["common"]
assert version("python-flint") == CONFIG["flint_version"]
ctx.prec = DEC["precision"]
ctx.threads = 1
R = arb
PI = R.pi()
G = R.const_euler().exp()
LOG2 = R(2).log()
a, b, eta, k, beta, u0, eps = (R(DEC[n]) for n in
                                ("a", "b", "eta", "k", "beta", "u0", "eps"))
c = 1-2*b
NU, SPAN = R(DEC["nu"]), R(DEC["span"])
BLOCKS, GRID, PIECES = (DEC[n] for n in ("blocks", "grid", "pieces"))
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
            def low(values):
                return min((x.lower() for x in values),default=None)
            def show(v):
                return "-" if v is None else v.str(6)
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
    speed = R(DEC["adaptive"]["speed"])
    assert speed < k and speed < u0/high*(1-e(R(LIMIT).log()))*tail
    lt(k, (1-eps)*(1-e(R(LIMIT).log()))*tail, "k < tail ratio at 10^8")
    print("  [ok] 5,761,454 odd primes below 10^8; C_* in [%s, %s]" % (low.str(12), high.str(12)))


# ---------------------------------------------------------------- 3. the weight, the zero sum and the majorant
def shc(t):
    return t.sinh()/t


@cache
def weight_constants():
    A, B = widths
    mu = (lam/2).exp()*A*shc(A/4)*shc(B/4)
    direct = (integral(lambda t, _: t/B*(t/2).exp(), 0, B)
              +integral(lambda t, _: (t/2).exp(), B, A)
              +integral(lambda t, _: ((A+B-t)/B)*(t/2).exp(), A, A+B))
    assert mu.overlaps(direct) and (mu-direct).abs_upper() < R("1e-30")
    assert 0 < B and A < LOG2 and A*4/3 < 1
    for width in (A,B):
        ell = 2*width
        F1 = width*shc(width/4)**2
        d = R(1)/10**10
        assert d < ell < 1
        E1 = -acb(-ell).ei().real
        cross = integral(lambda t, _: (-t).exp()/t, ell, 1)+integral(lambda t, _: (-t).exp()/t, 1, 80)
        assert 0 < E1-cross < R("1e-30")
        zs = []
        for parity in (0,1):
            cc = R(1)/4+R(parity)/2
            def phi(t, _):
                return (-t).exp()/t-(-cc*t).exp()*(1-t/ell)/(1-(-t).exp())
            zs.append(-PI.log()+integral(phi,d,ell)+E1+d*(cc+1/ell))
        assert max(zs) < BSTAR and zs[0]+2*F1 < R(3).log()+BSTAR
        # The elementary zero envelope also holds for every smaller width in the moving window.
        assert 1+3*ell/4+R(-1).exp()-PI.log() < 2
        assert 2*F1 < R(3).log()
    # Work with the translated tent itself. Bound its Fourier L1 norm in log(n)
    # after multiplying by sqrt(n/x). See Section 12.3 of main.tex, equation (v2-A).
    rmin, rmax = 1-RATIO/2, 1+RATIO
    # Plancherel and weighted Cauchy-Schwarz: ||Fhat||_1/(2pi) <= sqrt(||F||_2 ||F'||_2).
    sq = A-B/3
    norm2 = RATIO*sq/2+rmax*(2*(shape-R(1)/3)).sqrt()
    lt(B*(1/rmin+R(1)/2),1,"monotonicity on rising and falling ramps")
    lt((NU/rmin).log(),SPAN,"translated support")
    lt(2*RATIO,NU,"upper support")
    return dict(mu=mu,xi=R(1),A0=norm2,V=R(1),Om=2*RATIO,width=2*lam/rmin)


# ---------------------------------------------------------------- 4. smooth counts (Section 6.5)
SMALL = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


@cache
def _density(exponent, top):
    return density_table(ball(exponent)*BASE, top)

def density_table(T, top):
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
    return table[min(j, len(table)-1)]


# ---------------------------------------------------------------- 5. frozen constants
def delay(s, j):
    end = s-4

    def f(x, flag):
        logs = ((s-1)/(3+x)).log(analytic=flag)
        if j:
            logs += (1+end-x).log(analytic=flag)
        return (1+x).log(analytic=flag)*logs/(2+x)
    return integral(f, 0, end)


def triple():
    """Evaluate H(1) for the switched main term."""
    def f(u, flag):
        x = 1-u
        lg = ((x-b)/b).log(analytic=flag)
        return 2*lg/(x*u)
    return integral(f, a, b)+R(2)/3*integral(f, b, c)


def pair_mass(tq, weight):
    """int over u >= a, v >= b, u+v < t of w(u)/(uv); w = 1 for u < b and w = weight for u >= b. t is an exact fraction."""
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
    print("range conditions at L >=", BASE)
    z, y = a*BASE, b*BASE                                # log z and log y at the profile base
    assert 0 < a < b < c < 1-b
    assert Fraction(DEC["a"]) == Fraction(1, 10) and aq+3*bq >= 1   # z y^3 >= N
    lt(R(LIMIT).log(), z, "log z > log 10^8")
    lt(R(1)/12, a, "a > 1/12: at most 5 primes >= z divide d < sqrt N")
    lt(R(1)/4, b, "b > 1/4: at most 1 prime >= y divides m < sqrt N")
    for t in (t1, *levels, t3):
        lt(R(10**9).log(), (t*BASE-beta)/k, "log H_i > log 10^9")
        lt(t/k, R(1)/2, "log H_i < L/2")
    assert 1 < t3/b < 3
    assert 0 < startq < aq and aq+3*bq >= 1
    assert 0 < k < 1 and 1 < beta/k < 2
    assert all(t*BASE/k > 2 for t in (t1,*levels,t3))
    assert RATIO < 2 and (1-RATIO/2)*BASE.exp()/NU > 1
    assert (1-b)*BASE > NU.log() and ELL/2*4/3 < 1
    assert 2*RATIO < NU
    lt(e(z), eps, "e(log z) < eps")
    lt((-z).exp(), eps, "1/z < eps")
    lt(1-eps, 1-e(z), "lower Mertens bound at z")
    lt((1+e(z))/(1-1/(z.exp()-2)), 1+eps, "upper Mertens bound at z")
    lt((1+1/(z.exp()-2))**10, 1+eps, "primes >= z dividing h")
    lt(RATIO, NU, "|h| <= X < N")
    # the triple density near 1
    lt(3*b, 1-SPAN/BASE, "3b < 1 - 1.5/L")
    lt(((1-a-b)/b).log(), 1, "log((1-a-b)/b) < 1 (increasing kernel)")
    # Bordignon-Starichkova Lemma 3 with X2 = y/2
    X2 = y-LOG2
    lt(R(4*10**18).log(), X2, "log(y/2) > log(4e18)")
    lt(q_grh(X2), R("0.64"), "q_G_plus(y/2) < 0.64")
    lt((1-a-b)/6*BASE+eta.log(), X2/2, "R_j <= sqrt(y/2) at the profile base")
    lt((1-a-b)/6, b/2, "R_j <= sqrt(y/2), slope in L")
    lt(7, eta*(b*BASE/6).exp(), "R_j >= 7")
    lt(2, R("0.01")*2*(y/2).exp()*y, "deleted prime: 2 <= 0.01 phi(r) sqrt(Y) log Y")
    # constants
    wt = weight_constants()
    mu, xi = wt["mu"], wt["xi"]
    kappa1 = R(2)/3*R(2).zeta()*R(3).zeta()/R(6).zeta()
    lt(kappa1, R("1.2958"), "kappa_1")
    O, ordinary, main_terms = (R(1), [], []) if bridge else ordinary_terms()
    H1 = triple()
    cP = (1+eps)**2*G/(2*t3)
    slope = O-cP*H1*xi
    mq, mr = (c/a).log()+2*e(z), ((1-a-b)/b).log()+2*e(y)
    # blocks
    # aq and bq are exact global fractions.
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
    # tail: every loss except the two main terms decreases above the profile base (Section 9)
    for t in (t1, *levels):
        lt(beta/k, BSTAR, "beta/k < B*")
        lt(2+int(moving), (R(1)/2-t/k)*BASE, "E_A decreases: degree 2")
    lt(2+int(moving), (R(1)/2-t3/k)*BASE, "top large-sieve term: degree 2")
    lt(4+int(moving), b/2*BASE, "middle large-sieve term: degree 4")
    lt(4+int(moving), (a+b)/2*BASE, "middle large-sieve term: degree 4 (n side)")
    lt(3+int(moving), (b/6-Delta/2)*BASE, "1/R_j term: degree 3")
    lt(4+int(moving), b/6*BASE, "small conductors: degree 4")
    lt(3+int(moving), a*BASE, "centering: degree 3")
    lt(2+int(moving), a/2*BASE, "prime measures: degree 2")
    lt(3+int(moving), BASE/2, "prime powers: degree 3")
    names = dict(O=O, H1=H1, mu=mu, xi=xi, A0=wt["A0"], V=wt["V"], Om=wt["Om"], width=wt["width"], mq=mq, mr=mr,
                 sumAB=sum((r[2] for r in rows), R(0)), slope=slope)
    for n, v in names.items():
        print("   ", n, "=", v.str(16))
    return dict(names, ordinary=ordinary, main_terms=main_terms, cP=cP, kappa1=kappa1, rows=rows, Delta=Delta)


# ---------------------------------------------------------------- 6. the budget K(L)
def mass_bound(L):
    return shape/(1+shape)/(L+1) if moving else weight_constants()["mu"]


def ordinary_error(t,d,L):
    lh = (t*L-beta)/k
    xh = NU.sqrt()*(-L/2).exp()
    arch = shape.sqrt()*(lh+BSTAR)
    tiny = lh+1
    if moving:
        arch = shape.sqrt()*(t/k+BSTAR/BASE)*L
        tiny = t/k*L
    return L/(u0*mass_bound(L))*d*lh.exp()*xh*(arch+tiny*xh)


def budget(L):
    L = R(L)
    assert L >= BASE
    F = fixed()
    mu, rows = mass_bound(L), F["rows"]
    main = F["cP"]*F["H1"]*F["xi"]
    components = 2 if shape_q > 1 else 1
    kernel_max = 2*((1-a-b)/b).log()/(1-a)
    measure = F["cP"]*(components*F["Om"]/mu*L*4*e(b*L)*F["mq"]*F["mr"]
                       +2*e(a*L)*kernel_max)
    EA = R(0)
    for t, d in F["ordinary"]:
        EA += ordinary_error(t,d,L)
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




@cache
def medium_integral(lq, hq, tq, small):
    """Integral F((T-ku)/v)/v du/u, v=u below a and v=a above.
    For s>5 monotonicity permits the constant F(5).
    """
    kq = Fraction(DEC["k"])
    def inverse(s):
        return tq/(kq+s) if small else (tq-aq*s)/kq

    def J(v):
        if v <= 0:
            return R(0)
        return integral(lambda x, flag: (1+x).log(analytic=flag)/(2+x), 0, ball(v))

    total = R(0)
    end = min(hq, max(lq, inverse(5)))
    if end > lq:
        f5 = 2*G/5*(1+J(Fraction(2)))
        total = f5*(ball(1/lq-1/end) if small else ball(end/lq).log()/a)
        lq = end
    if lq == hq:
        return total
    l, h, T = map(ball, (lq,hq,tq))
    def primitive(u, flag=False):
        return (u*(T-k*l)/(l*(T-k*u))).log(analytic=flag) if isinstance(u, acb) else (u*(T-k*l)/(l*(T-k*u))).log()
    def cut(u):
        return max(Fraction(0), (tq-kq*u)/(u if small else aq)-3)
    left, right = cut(hq), cut(lq)
    val = primitive(h)*(1+J(left))
    if right > left:
        def kernel(x, flag):
            u = T/(k+3+x) if small else (T-a*(3+x))/k
            return (1+x).log(analytic=flag)/(2+x)*primitive(u,flag)
        val += integral(kernel, ball(left), ball(right))
    return total+2*G/T*val


def ordinary_terms():
    kq = Fraction(DEC["k"])
    lo = startq
    w = ball(lo)
    assert 4 < t1/w
    s = (t1/w).min(6)
    first = 2*G/(w*s)*((s-1).log()+delay(s,0))
    # Compare the retained singular series below N^start with the one below z.
    assert (1+1/((w*BASE).exp()-2))**math.ceil(1/lo) < 1+eps
    O = (1-eps)/(1+eps)*first
    support = []
    main_terms = [O]
    def admissible(u):
        Z = ball(u)*BASE
        assert Z > R(LIMIT).log()
        assert (1+e(Z))/(1-1/(Z.exp()-2)) < 1+eps and e(Z) < eps
    admissible(lo)
    def tau(t):
        return (t-beta/BASE)/k
    support.append((t1, density_at(_density(lo,8),tau(t1)/w)))
    assert aq in edges and edges[-1] == bq
    for hi, tq in zip(edges, levelq, strict=True):
        assert lo < hi
        small = hi <= aq
        assert small or lo >= aq
        T = ball(tq)
        weight = R(1) if small else R(1)/2
        # For the medium bin shrink the upper sieve as far as the F(s)=2G/s branch permits.
        cap = hi if small else min(aq,(tq-kq*lo)/3)
        mincut = lo if small else min(aq,(tq-kq*hi)/3)
        admissible(mincut)
        assert tq-kq*hi > cap and ball(tq-kq*hi)*BASE > beta
        # F(s) <= 2G for all s>=1, and both factors in F(s(u))/v have interval superlevel sets.
        mass = medium_integral(lo,hi,tq,small)+2*e(ball(lo)*BASE)*2*G/ball(mincut)
        cost = weight*(1+eps)/(1-(-ball(lo)*BASE).exp())*mass
        O -= cost
        main_terms.append(-cost)
        # Subdivide again for counting smooth moduli. Rounding the dominating
        # smoothness exponent UP lets adjacent cells share an exact table.
        d = R(0)
        bins = DEC["density_bins"]
        den = DEC["cutoff_denominator"]
        for j in range(bins):
            left = lo+(hi-lo)*j/bins
            right = lo+(hi-lo)*(j+1)/bins
            v = right if small else min(aq,(tq-kq*left)/3)
            v = Fraction(math.ceil(v*den),den)
            table = _density(v,8)
            assert PIECES % bins == 0
            for i in range(PIECES//bins):
                stride = (hi-lo)/PIECES
                l, h = ball(left+i*stride), ball(left+(i+1)*stride)
                d += ((h/l).log()+2*e(l*BASE))*density_at(table,(tau(T)-h)/ball(v))
        support.append((T,weight*d))
        lo = hi
    return O, support, main_terms


def configure(profile):
    global a,b,c,aq,bq,startq,edges,levelq,levels,t1,t3,BASE,RATIO,ELL,lam,BSTAR,shape,shape_q,widths,moving,bridge
    aq, bq = Fraction(DEC["a"]),Fraction(profile.get("finite_b",DEC["b"]))
    a,b = ball(aq),ball(bq)
    c = 1-2*b
    startq = Fraction(profile["start"])
    edges = [Fraction(v) for v in profile["edges"]]
    levelq = [Fraction(v) for v in profile["levels"]]
    levels = list(map(ball,levelq))
    t1,t3 = R(profile["t1"]),R(profile["t3"])
    BASE = R(profile["base"])
    moving = profile["ratio"] == "moving"
    RATIO = (1+1/BASE) if moving else R(profile["ratio"])
    bridge = bool(profile.get("bridge"))
    shape_q = Fraction(profile.get("shape","1"))
    assert shape_q >= 1
    shape = ball(shape_q)
    ELL,lam = RATIO.log(),RATIO.log()/2
    widths = (ELL*shape/(1+shape),ELL/(1+shape))
    BSTAR = ((1+shape)*(BASE+1)/2).log()+2 if moving else (1/(2*widths[1])).log()+2
    fixed.cache_clear()
    _density.cache_clear()
    weight_constants.cache_clear()


def uniform_budget(L):
    K, parts = budget(L)
    end = L+DEC["early_span"]
    assert end > L
    gain = (NU/RATIO).log()/end*parts["main"]
    tail = budget(end)[0]
    return (K+gain).min(tail), parts, gain, tail


def count_bound(K,L):
    if moving:
        return (K*u0/(RATIO*(1+eps))*shape/(1+shape)
                *(BASE/(BASE+NU.log()))**2*BASE/(BASE+NU.log()+1))
    return K*u0*mass_bound(L)/RATIO*(BASE/L)**2/(1+eps)


def evaluate(profile):
    configure(profile)
    shift = (NU/RATIO).log()
    L = BASE if moving else BASE+shift
    K, parts, gain, tail = uniform_budget(L)
    print("early gain",gain.str(12),"tail margin",tail.str(12))
    for name,v in parts.items():
        print("loss",name,v.str(14))
    coef = count_bound(K,L)
    print("K",K.str(15),"coefficient",coef.str(15),flush=True)
    lt(R(profile["coefficient"]),coef,"requested count coefficient")
    if "published_lower_bounds" in profile:
        lt(R(profile["published_lower_bounds"]["tail"]), coef, "published tail lower bound")


def verify_cell(profile,lo,hi):
    import lee
    opts = DEC["adaptive"]
    spec = profile["finite"]
    saved = {key:opts[key] for key in opts["fine"]}
    if lo < spec["floor"]:
        opts.update(opts["edge"])
    elif lo < spec["floor"]+opts["fine_span"]:
        opts.update(opts["fine"])
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            return lee.slab(sys.modules[__name__],dict(profile,finite_b=spec["b"],shape=spec["shape"],
                            switch_grid=opts["switch_grid"]),lo,hi)
    finally:
        opts.update(saved)


def cover(profile):
    target=R(profile["coefficient"])
    lo,join=profile["finite"]["floor"],profile["base"]
    margins=[]
    def piece(left,right):
        coef,terms=verify_cell(profile,left,right)
        if not coef > target:
            assert right-left>1, (left,right,"finite slab misses the target",coef,target)
            mid=(left+right)//2
            piece(left,mid)
            piece(mid,right)
            return
        margins.append(coef)
        print(f"SLAB {left} {right} count {coef.str(13)}",
              " ".join(f"{k}={v.str(9)}" for k,v in terms.items()),flush=True)
    first = profile["finite"]["edge_floor"]
    assert first <= lo < join
    for left in range(first,lo):
        piece(left,left+1)
    for width in DEC["adaptive"]["widths"]:
        assert width>0
        end=min(join,lo+width)
        piece(lo,end)
        lo=end
        if lo==join:
            break
    minimum = reduce(arb.min, margins)
    assert lo == join and minimum > target
    lt(R(profile["published_lower_bounds"]["finite"]), minimum, "published finite lower bound")
    print("FINITE COVER PASSED", len(margins), "slabs; minimum", minimum.str(15), flush=True)


def verify_quadratures():
    """Check the tail antiderivative against direct monotone enclosures on every band."""
    lo = startq
    for hi,T in zip(edges,levelq,strict=True):
        small = hi <= aq
        n = DEC["quadrature_check_pieces"]
        lower = upper = R(0)
        def F_at(x):
            v = x if small else aq
            s = min(Fraction(5),(T-Fraction(DEC["k"])*x)/v)
            J = (integral(lambda t,flag:(1+t).log(analytic=flag)/(2+t),0,ball(s-3))
                 if s>3 else R(0))
            return 2*G/ball(s)*(1+J)
        fl = F_at(lo)
        for i in range(n):
            l,h = lo+(hi-lo)*i/n,lo+(hi-lo)*(i+1)/n
            fh = F_at(h)
            weight = ball(1/l-1/h) if small else ball(h/l).log()/a
            lower += fl*weight
            upper += fh*weight
            fl = fh
        val = medium_integral(lo,hi,T,small)
        assert lower < val < upper
        lo = hi
    print("INDEPENDENT MONOTONE INTEGRAL BRACKETS PASSED")


def diagnostics():
    import finite
    D=CONFIG["diagnostic"]
    opts=DEC["adaptive"]
    saved={key:opts[key] for key in ("grid","growth","explicit_limit")}
    opts.update({key:D[key] for key in saved})
    try:
        p=dict(CONFIG["profiles"]["wide_positive"],**D)
        with contextlib.redirect_stdout(io.StringIO()):
            _,parts=finite.slab(sys.modules[__name__],p,D["base"],D["stop"],list(map(Fraction,D["cuts"])))
        assert parts["K"] < 0
        print("SPECTRAL DIAGNOSTIC",D["base"],D["stop"],
              " ".join(f"{key}={v.str(12)}" for key,v in parts.items()))
        small=R(D["small_log"])
        assert b*(small+NU.log())-LOG2 < R(4*10**18).log()
        print("LOW-END DOMAIN",small,"log(y/2) upper",(b*(small+NU.log())-LOG2).str(10),
              "required",R(4*10**18).log().str(10))
        # Example work estimate for independent tests, one per allowed even shift.
        count=3*small.exp()/4-2
        print("EXPLICIT-SHIFT COST at log X = 60; shifts >",count.lower().str(8),
              "years at 10^9/s >", (count/(10**9*36525*864)).lower().str(8))
    finally:
        opts.update(saved)


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("profiles",nargs="*")
    parser.add_argument("--explore",action="store_true",help="omit the common prime/head verification")
    parser.add_argument("--diagnostic",action="store_true",help="only the failed target diagnostics")
    parser.add_argument("--cell",nargs=2,type=int,metavar=("FROM","TO"))
    args=parser.parse_args()
    if args.cell:
        assert len(args.profiles)==1 and args.cell[0]<args.cell[1]
        coef,terms=verify_cell(CONFIG["profiles"][args.profiles[0]],*args.cell)
        print("CELL count",coef.str(15),{k:v.str(10) for k,v in terms.items()})
    elif args.diagnostic:
        diagnostics()
    else:
        if not args.explore:
            check_head()
            check_primes()
        for name in args.profiles or CONFIG["profiles"]:
            profile=CONFIG["profiles"][name]
            print("PROFILE",name,flush=True)
            evaluate(profile)
            verify_quadratures()
            cover(profile)
        if not args.profiles:
            diagnostics()
        print("PROFILE CHECKS PASSED" if args.explore else "ALL REQUESTED CHECKS PASSED")
