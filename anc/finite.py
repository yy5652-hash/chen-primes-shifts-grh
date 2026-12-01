"""Finite L slabs: smoothed three-prime GRH fees and two adaptive Buchstab sweeps."""
from fractions import Fraction
from flint import arb
from adaptive import ordinary_main, sweep
R = arb


def slab(c,p,start,stop,cutoffs):
    lo,hi = R(start),R(stop)+1
    assert c.NU.log() < 1 and lo > 2
    aq,bq = Fraction(p.get("finite_a","0.1")),Fraction(p["finite_b"])
    a,b = c.ball(aq),c.ball(bq)
    assert aq >= Fraction(1,10) and aq+3*bq >= 1 and aq < bq <= Fraction(1,3)
    c.configure(dict(p,base=start))
    r = c.RATIO
    assert 1<r<2 and 2*r<c.NU and (1-r/2)*lo.exp()/c.NU>1
    wt = c.weight_constants()
    mu = c.mass_bound(hi)
    zstar = ((1+c.shape)*(hi+1)/2).log()+2 if c.moving else c.BSTAR
    O = ordinary_main(c,lo,hi,aq,bq,mu,zstar)
    P = c.DEC["adaptive"]
    ramp,fall = R(P["ramp"]),R(P["fall"])
    l, g = a-ramp/lo, b-ramp/lo
    assert l*lo/2 > 8 and 0<l<g<1/2
    assert ((1-l-g)/g).log()<1
    def kernel(t):
        return 2*((t-g)/g).log()/t
    # The pair kernel increases on [2g,1-l]. Thus K(1-u) decreases.
    def surface(end):
        end = end.min(1-2*g)
        assert end > l
        pieces = P["surface_pieces"]
        acc = R(0)
        for i in range(pieces):
            u,v = l+(end-l)*i/pieces,l+(end-l)*(i+1)/pieces
            acc += kernel(1-u)*(v/u).log()
        return acc
    mq,mr = (1/l).log()+2*c.e(l*lo),(1/g).log()+2*c.e(g*lo)
    multiplicity = 2 if c.shape_q>1 else 1
    angular = (2*surface(1-2*g)+surface(b+fall/lo))/3
    errors = 2*c.e(l*lo)*kernel(1-l)+4*multiplicity*c.e(g*lo)*mq*mr*wt["Om"]*hi/mu
    mass = (angular+errors).upper()
    # Local paper's general one-prime explicit formula, with these new window endpoints.
    def prime_norm(left,right):
        A = left*lo-ramp
        I = ((right*lo+fall)/A).log()
        J = 2*(1/ramp+1/fall)/A+5/A**2
        C = (I+J)/2
        extra = I*(-A/2).exp()/(1-(-2*A).exp())+(I+2*c.e(A/2))/2+2/(3*(1-1/R(2).sqrt()))
        assert A/2 > 8
        return C.max((12*C+extra)/19)
    norm_q = (2*prime_norm(a,1-2*b)+prime_norm(a,b))/3
    norm_s = prime_norm(b,1-a-b)
    rmin,rmax = 1-r/2,1+r
    broad,narrow = c.widths
    if c.moving:
        narrow = (1+1/hi).log()/(1+c.shape)
    I = broad/rmin.sqrt()
    J = 4*rmax**(R(3)/2)/narrow+4*rmax.sqrt()*r+r*(1+3*rmax)/4*I
    split = (J/I).sqrt()
    factor = (I*split+J/split)/R.pi()*norm_q*norm_s**2
    offset = 21+(4+split).log()
    def price(log_h):
        return c.NU.sqrt()*hi/(mu*mass)*factor*(log_h+offset)**3
    values = sweep(c,lo,hi,cutoffs,price)
    scale = 2**P["bits"]
    retention = (1-1/((l*lo).exp()-1))**3
    charges = []
    for d in cutoffs:
        assert aq < d < 1 and R(47).log()<c.ball(d)*lo and (1-c.ball(d))*lo > c.NU.log()
        T = c.ball(d)*lo
        local = (1+c.e(T))/(1-1/(T.exp()-2))
        charges.append((mass*(1+R(values[d][0][0])/scale)*local/(4*c.ball(d)*retention),d))
    switch,d = min(charges,key=lambda item:item[0].upper())
    # Weight of a wanted prime is <= 1; log p/L <= 1-log(nu/r)/hi in the triple charge.
    switch *= 1-(c.NU/r).log()/hi
    elementary = hi**2/(c.u0*mu)*((r-1)/((a*lo).exp()-1)+c.NU*(1+hi/c.LOG2)*(-lo/2).exp())
    K = O-switch-elementary
    scale_count = c.u0*mu/r*(lo/(lo+c.NU.log()))**2
    if c.moving:
        scale_count *= lo
    return K*scale_count,dict(O=O,switch=switch,elementary=elementary,K=K,angular=angular,
                             mass=mass,spectrum=factor,offset=offset,d=c.ball(d))
