"""Exact-integer Buchstab envelope, using the uniform sweep lemma in Section 12 of main.tex."""
import ctypes
import os
from pathlib import Path
from fractions import Fraction
from math import prod
from functools import cache
from itertools import combinations
from flint import arb

R = arb


def ceil_ball(x):
    return int(x.upper().ceil().unique_fmpz())


def step(up, down, jump, denominator, scale, implicit):
    order = range(len(up)-1,-1,-1) if implicit else range(len(up))
    for i in order:
        u, d = up[i], down[i]
        j = i+jump
        child = down[j] if j < len(up) else scale
        up[i] = u+(u+child+denominator-1)//denominator
        down[i] = min(scale,d+(d+up[j]+denominator-1)//denominator) if j < len(up) else scale


def run_steps(up,down,jumps,growth,scale):
    native_path = os.environ.get("CHEN_SLAB_NATIVE")
    lib = Path(native_path) if native_path else Path(__file__).with_name("slab_native.so")
    if lib.is_file() and max(up+down).bit_length() <= 64:
        word, index = ctypes.c_uint64, ctypes.c_size_t
        buf = word*len(up)
        upper,lower = buf(*up),buf(*down)
        fn = ctypes.CDLL(str(lib)).sweep_steps
        fn.argtypes = [ctypes.POINTER(word),ctypes.POINTER(word),index,
                       ctypes.POINTER(index),index,word,word]
        fn.restype = ctypes.c_int
        if fn(upper,lower,len(up),(index*len(jumps))(*jumps),len(jumps),growth,scale)==0:
            return list(upper),list(lower)
    for jump in jumps:
        step(up,down,jump,growth,scale,True)
    return up,down


def sweep(c, low, high, cuts, price, affine=False):
    """Price excludes the outer factor exp((xi-1/2)L). Cuts are exact fractions."""
    P = c.DEC["adaptive"]
    grid, scale, growth = P["grid"], 2**P["bits"], P["growth"]
    primes = P["head"]
    assert primes == list(c.odd_primes(primes[-1]+1)) and primes[-1] >= 11
    assert grid % 2 == 0 and growth > 0 and low <= high
    size = grid//2+1
    # Exact sifting on h head primes costs at most 2^h after division by the head mass.
    xi = [R(i)/grid for i in range(size)]
    factors = [scale*((v-R(1)/2)*low).exp() for v in xi]
    def exact(head):
        cost = R(2**len(head))
        log_h = R(prod(head)).log()/(2 if affine else 1)+R(3).log()
        return [ceil_ball(f*cost*price(v*high+log_h)) for v,f in zip(xi,factors)]
    up = exact([])
    down = [min(scale,u) for u in up]
    for j,p in enumerate(primes):
        shift = ceil_ball(R(p).log()*grid/low)
        step(up,down,shift,p-2,scale,False)
        alternative = exact(primes[:j+1])
        up = list(map(min,up,alternative))
        down = list(map(min,down,alternative))
        if j+1 == P["raw_head"]:
            options = head_options(tuple(primes[:j+1]))
            log_h = R(prod(primes[:j+1])).log()+R(3).log()
            fees = [f*price(v*high+log_h) for f,v in zip(factors,xi)]
            for arr,choices in zip((up,down),options):
                for gap,mult in choices:
                    g,m = ceil_ball(scale*c.ball(gap)), c.ball(mult)
                    arr[:] = [min(v,g+ceil_ball(f*m)) for v,f in zip(arr,fees)]
    explicit = list(c.odd_primes(P["explicit_limit"]+1))
    assert explicit[:len(primes)] == primes
    for p in explicit[len(primes):]:
        step(up,down,ceil_ball(R(p).log()*grid/low),p-2,scale,False)
    volume = prod((Fraction(p-2,p-1) for p in explicit),start=Fraction(1))
    x = (c.u0/c.ball(volume)/high).lower()
    ratio = 1+R(1)/growth
    results = {}
    for cut in sorted(set(cuts)):
        v = c.ball(cut)
        assert v*low > R(explicit[-1]+1).log()
        end = (v/(1-c.e(v*low))).upper()
        jumps = []
        while x < end:
            right = (x*ratio).lower()
            assert right > x
            jump = ceil_ball(right*grid/R(P["speed"]))
            assert 0 < jump < size
            jumps.append(jump)
            x = right
        up,down = run_steps(up,down,jumps,growth,scale)
        assert all(u<=v for u,v in zip(up,up[1:]))
        assert all(d<=v for d,v in zip(down,down[1:]))
        results[cut] = (up.copy(),down[0])
    return results


def ordinary_main(c, low, high, aq, bq, mu_min, zero_max):
    P = c.DEC["adaptive"]
    grid, scale = P["grid"], 2**P["bits"]
    xinv = c.NU.sqrt()*(-low/2).exp()
    def price(log_h):
        return c.NU.sqrt()/mu_min*(c.shape.sqrt()*(log_h+zero_max)+(log_h+1+2*R(prod(P["head"])).log())*xinv)
    up, root = sweep(c,low,high,[aq],price,affine=True)[aq]
    left, right = aq,bq
    charge = R(0)
    for i in range((left*grid).__floor__()+1, (right*grid).__ceil__()+1):
        stop = min(right,Fraction(i,grid))
        charge += c.ball(stop/left).log()*(1+R(up[i])/scale)
        left = stop
    assert left == right
    a, b = c.ball(aq), c.ball(bq)
    peak = 1+R(up[(right*grid).__ceil__()])/scale
    charge = (charge+2*c.e(a*low)*peak)/(1-(-a*low).exp())/2
    bracket = 1-R(root)/scale-charge
    assert bracket > 0
    tail = (1+1/((a*low).exp()-2))**(-(-1//aq))
    return (1-c.e(a*low))*bracket/(a*tail)


@cache
def head_options(raw):
    """Worst model gap and Fourier multiplier per cap, over every deletion pattern."""
    def divisors(primes):
        return [prod(s) for n in range(len(primes)+1) for s in combinations(primes,n)]
    caps = divisors(raw)
    bounds = {(side,D):[Fraction(0),Fraction(0)] for side in (0,1) for D in caps}
    for mask in range(1<<len(raw)):
        primes = tuple(p for i,p in enumerate(raw) if mask>>i & 1)
        ds = divisors(primes)
        phi = {d:prod(p-1 for p in primes if d%p==0) for d in ds}
        num = {d:prod(p-2 for p in primes if d%p==0) for d in ds}
        V = Fraction(num[max(ds)],phi[max(ds)])
        def mass(poly):
            return sum((Fraction(v,phi[d]) for d,v in poly.items()),Fraction(0))
        @cache
        def build(n,D):
            if n==0:
                return {1:1},{1:1}
            p=primes[n-1]
            upper,lower=build(n-1,D)
            if p>D:
                return upper,{}
            cu,cl=build(n-1,D//p)
            U=upper|{p*d:-v for d,v in cl.items()}
            A=lower|{p*d:-v for d,v in cu.items()}
            return U,A if mass(A)>0 else {}
        for D in caps:
            for side,poly in enumerate(build(len(primes),D)):
                for active in ds:
                    val=sum(v for d,v in poly.items() if active%d==0)
                    assert val>=int(active==1) if side==0 else val<=int(active==1)
                gap=(mass(poly)/V-1)*(1 if side==0 else -1)
                fold=sum(num[f]*abs(sum((Fraction(v,phi[d]) for d,v in poly.items() if d%f==0),Fraction(0))) for f in ds)/V
                bound=bounds[side,D]
                bound[:]=max(gap,bound[0]),max(fold,bound[1])
    result=[]
    for side in (0,1):
        pairs=set(tuple(bounds[side,D]) for D in caps)
        result.append(sorted((g,m) for g,m in pairs if not any((h,n)!=(g,m) and h<=g and n<=m for h,n in pairs)))
    return result
