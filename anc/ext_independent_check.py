"""Second calculation of K(L). It imports nothing from ext_certificate.py.

mpmath/numpy, NOT interval arithmetic, so everything here is NUMERICAL. Adapted from t1_independent_check.py, published with
doi:10.5281/zenodo.24653112, with every constant recomputed. F and f come from Taylor series of the delay equations, O from direct quadrature, H(1) from nested quadrature,
H'(1) from a one-sided difference, and B_0, B_1 from the frequency domain. The constants of the majorant V come from a grid in h:
the script checks V >= W(n-h) point by point and integrates both weights directly. It has its own smooth-count table, block integrals and prime sieve.
"""
import math
import sys

import mpmath as mp
import numpy as np

mp.mp.dps = 30
m = mp.mpf
a, b, t1, t2, t3, eta = m("0.1"), m("0.3"), m("0.4798"), m("0.4785"), m("0.4719"), m("0.5")
k, beta, u0, eps = m("0.99978"), m("1.542"), m("0.7413"), m("9e-8")
RAT, NU, BST = m("1.01"), m("2.03"), m("3.8895")
G, ELL, c, B470 = mp.exp(mp.euler), mp.log(RAT), 1-2*b, m(780)
lam = ELL/2
e = lambda t: 3*t*mp.exp(-t/2)/(8*mp.pi)

# ---- F and f by Taylor series on unit intervals, centre n+1/2
NT, h = 70, m("0.5")


def antider(co, value_left):
    r = [m(0)]+[co[i]/(i+1) for i in range(len(co)-1)]
    r[0] = value_left-mp.polyval(r[::-1], -h)
    return r


def over_s(co, centre):
    r = []
    for i, v in enumerate(co):
        r.append((v-(r[i-1] if i else 0))/centre)
    return r


SF, Sf = {1: [2*G]+[m(0)]*(NT-1)}, {1: [m(0)]*NT}
SF[2] = SF[1]
for n in range(2, 8):
    if n > 2:
        SF[n] = antider(over_s(Sf[n-1], n-h), mp.polyval(SF[n-1][::-1], h))
    Sf[n] = antider(over_s(SF[n-1], n-h), mp.polyval(Sf[n-1][::-1], h))


def F(s):
    n = int(s)
    return mp.polyval(SF[n][::-1], s-n-h)/s


def f(s):
    n = int(s)
    return mp.polyval(Sf[n][::-1], s-n-h)/s if s > 2 else m(0)


def ordinary():
    te = t2+(1-k)*a
    knots = [a]+[te-j*a for j in (5, 4, 3, 2) if a < te-j*a < b]+[b]
    J = mp.quad(lambda u: F((te-u)/a)/u, knots)/(2*a)
    return (1-eps)*f(t1/a)/a-J-2*eps*F((te-b)/a)/(2*a)


# ---- triple density: int rho(u)/u * K2(w-u) du, K2(X) = int dv/(v(X-v)) evaluated by quadrature
def K2(X):
    return mp.quad(lambda v: 1/(v*(X-v)), [b, X/2, X-b])


def H(w):
    return mp.quad(lambda u: K2(w-u)/u, [a, (a+b)/2, b])+m(2)/3*mp.quad(lambda u: K2(w-u)/u, [b, w-2*b])


# ---- weight and majorant, from a grid in kappa = h/x (x = 1)
def weight():
    W = lambda v: max(m(0), 1-abs(mp.log(v)-lam)/lam)/mp.sqrt(v)
    mu = mp.quad(W, [1, mp.exp(lam), RAT])
    out = dict(xi=m(0), A0=m(0), V=m(0), Om=m(0), width=m(0), top=m(0), low=m(9))
    grid = [-RAT/2+j*RAT/100 for j in range(0, 151)]
    checked = 0
    for kp in grid:
        r = lambda v: (v+kp)/v
        rmin, rmax = min(r(1), r(RAT)), max(r(1), r(RAT))
        v0 = mp.sqrt(RAT)
        n0, l1, amp = v0+kp, lam/rmin, mp.sqrt(rmax/r(v0))*mp.exp(-lam/2)
        V = lambda n: amp*mp.sqrt(n0/n)*max(m(0), 1-abs(mp.log(n/n0))/l1)
        for i in range(1, 100):
            v = 1+(RAT-1)*i/100
            assert V(v+kp)-W(v) > -m("1e-25")
            checked += 1
        A, Z = n0*mp.exp(-l1), n0*mp.exp(l1)
        out["xi"] = max(out["xi"], mp.quad(V, [A, n0, Z])/mu)
        out["A0"] = max(out["A0"], amp**2*n0)
        pts = [A*(Z/A)**(m(i)/400) for i in range(401)]
        out["V"] = max(out["V"], max(map(V, pts)))
        out["Om"] = max(out["Om"], max(n*V(n) for n in pts))
        out["width"] = max(out["width"], mp.log(Z/A))
        out["top"], out["low"] = max(out["top"], Z), min(out["low"], A)
    print("majorant V(n) >= W(n-h):", checked, "points;", {n: mp.nstr(v, 9) for n, v in out.items()},
          "log(N/low) =", mp.nstr(mp.log(NU/out["low"]), 6))
    # suprema over the grid against the bounds used in the proof
    bound = dict(xi="1.00759", A0="2.0151", V="1.01", Om="2.0176", top="2.03")
    assert all(out[n] < m(v) for n, v in bound.items()) and mp.log(NU/out["low"]) < 1.5
    return mu


def proof_constants():
    """The constants of the majorant (Section 7.1), computed again here."""
    q = mp.sqrt(RAT)
    Q1, Q2 = max(q, (1-q/2)/(1-RAT/2)), max(q, (m(1)/2)/(1-q/2))
    l1 = lam/(1-RAT/2)
    sh = lambda t: mp.sinh(t)/t
    return dict(xi=mp.sqrt(Q2)*Q1*(sh(l1/4)/sh(lam/4))**2, A0=Q2*(1+q), V=mp.sqrt(Q2)*mp.exp((l1-lam)/2),
                Om=mp.sqrt(Q2)*mp.exp(lam/2)*(1+q), width=2*l1)


def Bfreq(kappa):
    """Frequency form of B_kappa; tail beyond T from K = (1-cos(lam t)) 2/(lam t^2), Re psi ~ log(t/2)."""
    K = lambda t: 2*(1-mp.cos(lam*t))/(lam*t*t)
    per, n = 2*mp.pi/lam, 60
    rpsi = lambda t: mp.re(mp.digamma(mp.mpc(m("0.25")+m(kappa)/2, t/2)))
    v = mp.quad(lambda t: K(t)*rpsi(t) if t else lam*rpsi(m(0)), [0, 1, 3, 10, 30, 100, 300]+[per*j for j in range(1, n+1)])
    T = per*n
    tail = 2/lam*((mp.log(T/2)+1)/T)
    tail -= 2/lam*mp.quadosc(lambda t: mp.cos(lam*t)*mp.log(t/2)/t**2, [T, mp.inf], omega=lam)
    return -mp.log(mp.pi)+(v+tail)/mp.pi


# ---- smooth counts: own floating implementation of (5.9), full window sums
def table(T, top=7, g=512):
    odd = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    res = [(0.5*math.prod(1-1/p**2 for p in odd[:n]), 2.0**(n-1)) for n in (0, 2, 4, 6, 10)]
    off = g
    D = np.ones(off+g*top+1)                 # D[off+j] = D_j, ones for j <= 0
    back = math.ceil(3072/T)
    for j in range(1, g*top+1):
        s = j/g
        cand = [D[off+j-1]]+[x+y*math.exp(-s*T) for x, y in res]
        older = D[off+j-back] if j-back > -off else 1.0
        cand.append((D[j:off+j].sum()/g+(0.37*D[j]+older+math.exp(-6))/T)/s)
        D[off+j] = min(cand)
    return D[off:]


def smooth():
    D = table(float(a*B470))
    at = lambda w: D[max(0, math.floor(512*float(w)))]
    ta = lambda t: (t-beta/B470)/k
    v = [a+(b-a)*i/512 for i in range(513)]
    return (at(ta(t1)/a),
            sum((mp.log(v[i+1]/v[i])+2*e(a*B470))*at((ta(t2)-v[i+1])/a) for i in range(512)))


# ---- blocks: one-dimensional integral of the inner logarithm Q(u), not a difference of cumulative functions
def blocks():
    mq = mp.log(c/a)+2*e(a*B470)
    D = (1-a-2*b)/48
    out = []
    for j in range(1, 49):
        lo, hi = a+b+(j-1)*D, a+b+j*D
        Q = lambda u: mp.log((hi-u)/max(b, lo-u))/u
        cuts = sorted({a, hi-b} | {x for x in (lo-b, b) if a < x < hi-b})
        A2 = A1 = m(0)
        for x, y in zip(cuts, cuts[1:]):
            part = mp.quad(Q, [x, y])
            big = (x+y)/2 > b
            A2 += part*(m(8)/9 if big else 1)
            A1 += part*(m(2)/3 if big else 1)
        extra = 2*e(b*B470)*mq+2*e(a*B470)
        N2 = mp.log(1+(D+2*lam/(1-RAT/2)/B470)/max(b, 1-hi-m("1.5")/B470))+2*e(b*B470)
        out.append((lo, hi, mp.sqrt((A2+extra)*N2), A1+extra))
    return out, D, mq


def main():
    O = ordinary()
    H1 = H(m(1))
    d = m("1e-4")                    # one-sided difference: the formula for H in Section 7.3 holds for w <= 1 only
    dH = (3*H1-4*H(1-d)+H(1-2*d))/(2*d)
    print("H(w) increases on a grid in [1-1.5/780, 1]:", all(H(1-m(i)*m("1.5")/780/10) > H(1-m(i+1)*m("1.5")/780/10) for i in range(10)))
    mu = weight()
    W = proof_constants()
    d1, d2 = smooth()
    bl, D, mq = blocks()
    mr = mp.log((1-a-b)/b)+2*e(b*B470)
    cP = (1+eps)**2*G/(2*t3)
    print("O", mp.nstr(O, 14), "H(1)", mp.nstr(H1, 14), "H'(1)", mp.nstr(dH, 10), "mu", mp.nstr(mu, 14))
    print("d1", mp.nstr(d1, 12), "d2", mp.nstr(d2, 12), "sum NA*NB", mp.nstr(sum(r[2] for r in bl), 14),
          "limit of K", mp.nstr(O-cP*H1*W["xi"], 12))
    B = [Bfreq(0), Bfreq(1)]
    F1 = lam*(mp.sinh(lam/4)/(lam/4))**2
    print("B_0, B_1, B_0+2F(1):", *(mp.nstr(v, 10) for v in (B[0], B[1], B[0]+2*F1)))
    assert max(B) < BST and B[0]+2*F1 < BST+mp.log(3)
    certified = {780: "0.0210921474330", 800: "0.0347599704041", 1000: "0.0614961279708", 2000: "0.0619970931309"}
    for lX, want in certified.items():
        L = lX+mp.log(NU/RAT)
        N12 = mp.exp(-L/2)
        x12 = mp.sqrt(NU)*N12
        EP = cP*H1*W["xi"]+cP*W["Om"]/mu*L*(4*e(b*L)*mq*mr+2*e(a*L)*mr**2)
        EA = m(0)
        for t, dd in ((t1, d1), (t2, d2/2)):
            lh = (t*L-beta)/k
            EA += L/(u0*mu)*dd*mp.exp(lh)*x12*(lh+BST+(lh+1)*x12)
        kap1 = m(2)/3*mp.zeta(2)*mp.zeta(3)/mp.zeta(6)
        ls = small = m(0)
        for lo, hi, ab, A1 in bl:
            X, Y = mp.exp(hi*L), mp.exp((1-lo)*L)
            R = eta*mp.exp((1-hi)*L/6)
            ls += ab*(2*kap1*mp.exp((t3*L-beta)/k)+0.55*L*(1+L/2)*(mp.sqrt(X)+mp.sqrt(Y))+0.55*L*mp.sqrt(X*Y)/R)
            small += 0.55*L*R**2/3*1.29*W["V"]*(1-lo)*L*A1*mp.exp((1+hi)*L/2)
        tot = mp.sqrt(W["A0"])*x12*ls+NU*N12**2*small+16.5*W["V"]*L*NU*mp.exp(-a*L)
        ES = L**2/(4*u0*mu)*tot
        Eel = NU*L**2/(u0*mu)*(2*mp.exp(-a*L)+L/mp.log(2)*N12)
        K = O-EP-EA-ES-Eel
        print("log X =", lX, "independent K =", mp.nstr(K, 12), " certificate:", want, " difference:", mp.nstr(K-m(want), 3))
        assert abs(K-m(want)) < m("1e-8")
    # primes below 10^8, with a numpy sieve and long double cumulative sums
    sieve = np.ones(10**8//2, dtype=bool)
    sieve[0] = False
    for i in range(1, int(10**4)//2+1):
        if sieve[i]:
            sieve[2*i*(i+1)::2*i+1] = False
    p = 2*np.nonzero(sieve)[0]+1
    assert len(p) == 5761454
    logs = np.concatenate(([0], np.cumsum(np.log1p(1/(p[:-1].astype(np.longdouble)-2)))))
    ratio = np.longdouble("0.7413")*np.exp(logs)/np.log(p.astype(np.longdouble))
    sel = p >= 13
    i = np.argmin(ratio[sel])
    print("min over 13<=p<10^8 of u0/(Wp(p) log p):", ratio[sel][i], "at p =", p[sel][i], "(needs > 0.99978)")
    assert ratio[sel][i] > 0.99978
    print("INDEPENDENT CHECK PASSED (NUMERICAL)")


if __name__ == "__main__":
    main()
