"""Finite-slab switched large-sieve estimate using Lee's GRH bound for theta(t,chi)."""
from fractions import Fraction
from flint import arb
import adaptive

R = arb

def slab(c,p,start,stop):
    c.configure(dict(p,base=start,bridge=True))
    delta=(c.NU/c.RATIO).log()
    L=(R(start)+delta).lower()
    high=(R(stop)+(c.NU.log() if c.moving else delta)).upper()
    assert c.NU.log() < 1 and c.b*L > 119 and high >= L
    # Published Lee, Table 5 at log x_0 = 90, after dropping the negative Omega_2.
    lee_ratio = 1/(8*c.PI) + 1/(2*c.PI) + (R("1.44270") + R("4.24089"))/119
    assert lee_ratio + R("2.60976e-16")/119**2 < R(1)/4
    F = c.fixed()
    mu = c.mass_bound(L)
    mu_min = c.mass_bound(high)
    zmax = ((1+c.shape)*(high+1)/2).log()+2 if c.moving else c.BSTAR
    O = adaptive.ordinary_main(c,L,high,c.aq,c.bq,mu_min,zmax)
    # ordinary_main uses the full singular series; convert the switched term to the same unit
    # by its weaker published upper bound in units of the truncated series (S_z <= S).
    _,parts = c.budget(L)
    amp = (c.NU*F["A0"]).sqrt()
    inv = small = R(0)
    for left,right,ab,A1 in F["rows"]:
        gamma = ((1-right)/4).min(89/high)
        assert c.eta <= 1 and c.eta*(gamma*L).exp() > 3
        assert gamma*high < 90 and (gamma-F["Delta"]/2)*L > 3+int(c.moving)
        assert ((1-right)/2-gamma)*L > 4+int(c.moving)
        assert R("0.01")*L*(c.b*L/2).exp() > 1
        inv += amp*ab*R("0.55")*L/c.eta*((F["Delta"]/2-gamma)*L).exp()
        column = (1-left)**2/(2*c.b)+R("0.01")
        small += c.NU*R("0.55")/2*L**2*c.eta*column*A1*((gamma-(1-right)/2)*L).exp()
    pre = L**2/(4*c.u0*mu)
    parts.update(inv=pre*inv,small=pre*small)
    # Select the switched level on a rational grid. Only main, measure and top depend on t3.
    tau = c.t3
    best = None
    for i in range(*p["switch_grid"]):
        t = R(i)/10000
        assert c.b < t < 3*c.b and (R(1)/2-t/c.k)*L > 2+int(c.moving)
        assert (t*L-c.beta)/c.k > R(10**9).log()
        main,meas = parts["main"]*tau/t,parts["measure"]*tau/t
        top = parts["top"]*((t-tau)*L/c.k).exp()
        if best is None or main+meas+top < sum(best[:3]):
            best = main,meas,top,t
    main,meas,top,level = best
    kappa = 1-(c.NU/c.RATIO).log()/high
    switch = kappa*(main+meas+top+parts["inv"]+parts["small"]+parts["mid"]+parts["center"])
    el = high**2/(c.u0*mu_min)*((c.RATIO-1)/((c.a*L).exp()-1)+c.NU*(1+high/c.LOG2)*(-L/2).exp())
    K = O-switch-el
    coeff = c.u0*mu_min/c.RATIO*(R(start)/(R(start)+c.NU.log()))**2
    if c.moving:
        coeff *= start
    return K*coeff,dict(O=O,switch=switch,elementary=el,K=K,level=level,
                        main=main,top=top,measure=meas,inv=parts["inv"],small=parts["small"])
