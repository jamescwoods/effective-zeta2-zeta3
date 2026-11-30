"""Exact finite-index Barnes row checks. No irrationality exponent is inferred.
Run with --quad to add the rigorous independent trapezoid enclosure at n=1,2.
The upper vertical integral always has multiplier 1/(2*pi*i).
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, prod
import argparse

# For numerator plus shifts [a n+1, (a+L)n], a negative sign profile instead
# gives factors (t-j), a positive sign profile (t+j).
PROFILES = {
    'four_simple': (+1, ((0,3),(1,4),(2,3),(3,5)), ((8,6),), 1),
    'five_simple': (+1, ((0,4),(1,3),(1,2),(2,2),(3,3)), ((7,7),), 1),
    'four_double': (-1, ((0,7),(1,6),(2,7),(3,5)), ((1,12),(3,13)), 0),
    'split_bare': None,
    'matched_four': None,
    'disjoint_simple': (+1, ((0,2),(1,2),(0,3),(1,3)), ((5,2),(8,3)), 1),
    'five_double': (-1, ((0,7),(1,6),(2,5),(2,4),(3,3)), ((1,12),(3,13)), 0),
}

def factors(profile, n):
    if profile=='matched_four':
        jvals = [*range(3*n+2,4*n+2),*range(5*n+2,6*n+2)]
        roots = [c for j in jvals for c in (j,1-j)]
        poles = [*range(1,2*n+2),*range(-2*n,1)]
        assert not set(roots).intersection(poles)
        return roots,poles,F(factorial(2*n)**2, factorial(n)**4)
    if profile=='split_bare':
        return [], list(range(1,n+2))+list(range(-n,1)), F(factorial(n)**2)
    sign, nums, dens, base = PROFILES[profile]
    roots = [sign*j for a, l in nums for j in range(a*n+1,(a+l)*n+1)]
    poles = [j for b, m in dens for j in range(b*n+base,(b+m)*n+base+1)]
    assert not set(roots).intersection(poles) and min(poles)>=1
    norm = F(prod(factorial(m*n) for b,m in dens),
             prod(factorial(l*n) for a,l in nums))
    return roots, poles, norm

def poly_at_shifts(shifts):
    """Coefficients ascending of product (z + c)."""
    p = [1]
    for c in shifts:
        p = [c*p[0]] + [c*b+a for a,b in zip(p,p[1:])] + [p[-1]]
    return p

def quotient(num, den):
    a = num.copy()
    q = [0] * max(0,1+len(num)-len(den))
    for k in reversed(range(len(q))):
        v = a.pop()
        q[k] = v
        for j in range(len(den)-1):
            a[k+j] -= v*den[j]
    return q

def evaluate(poly, z):
    v = 0
    for c in reversed(poly):
        v = v*z+c
    return v

def barnes_row(profile, n):
    """Integral = z2*zeta(2)+z3*zeta(3)+const, all coefficients exact."""
    roots,poles,norm = factors(profile,n)
    order = Counter(poles)
    z2 = z3 = const = F(0)
    h2 = [F(0)]; h3 = [F(0)]
    for j in range(1,max(k if k>0 else 1-k for k in poles)):
        h2.append(h2[-1]+F(1,j*j)); h3.append(h3[-1]+F(1,j**3))
    pieces = []
    for k,o in order.items():
        a = [j-k for j in roots]
        b = [j-k for j in poles if j!=k]
        lead = norm*F(prod(a),prod(b))
        if o == 2:
            A = lead
            B = lead*(sum(F(1,j) for j in a)-sum(F(1,j) for j in b))
        else:
            assert o == 1
            A, B = F(0), lead
        pieces.append((k, A, B))
        idx = k if k>0 else 1-k
        signed_B = B if k>0 else -B
        z2 += signed_B; z3 += 2*A
        const -= signed_B*h2[idx-1]+2*A*h3[idx-1]
    q = quotient(poly_at_shifts(roots),poly_at_shifts(poles))
    # Newton polynomial moments on Re(t)=-1/2
    vals = [evaluate(q,x) for x in range(len(q))]
    for h in range(len(q)):
        const += norm*F((-1)**h *vals[0],h+1)
        vals = [v-u for u,v in zip(vals,vals[1:])]
    for arg in (F(1,3),F(3,2),F(11,4)):
        original = norm*prod(arg+i for i in roots)/prod(arg+i for i in poles)
        partial = sum(A/(arg+k)**2+B/(arg+k) for k,A,B in pieces)
        assert original == norm*evaluate(q,arg)+partial
    return z2,z3,const

def ceildiv(a,b):
    return -((-a)//b)

@lru_cache(maxsize=1)
def pi_enclosure():
    def atan_recip(d):
        # alternating series; use dyadic rounding to prevent denominator growth
        scale = 1<<1600
        lo = hi = 0; power = d; sign = 1
        for k in range(2000):
            den = (2*k+1)*power
            if den>scale:
                return F(lo-1,scale), F(hi+1,scale)
            lo += sign*scale//den; hi += ceildiv(sign*scale,den)
            sign = -sign; power *= d*d
        raise AssertionError
    a,b=atan_recip(5); c,d=atan_recip(239)
    return 16*a-4*d,16*b-4*c

@lru_cache(maxsize=1)
def exp_step():
    """Bounds exp(-2*pi/H), scaled by 2^BITS."""
    pl,ph=pi_enclosure()
    def neg_exp(x):
        # Alternating Taylor bounds at positive x<1
        scale=1<<BITS
        xl=x.numerator*scale//x.denominator
        xh=ceildiv(x.numerator*scale,x.denominator)
        lo=hi=scale; tl=th=scale
        for i in range(1,1000):
            tl=tl*xl//(scale*i); th=ceildiv(th*xh,scale*i)
            if i%2: lo-=th; hi-=tl
            else: lo+=tl; hi+=th
            if th<=1:
                return lo-1,hi+1
        raise AssertionError
    return neg_exp(2*ph/H)[0],neg_exp(2*pl/H)[1]

def real_at_grid_polys(shifts):
    # t=-1/2+ij/H. Product Re and Im at a variable integer j, after
    # multiplying each factor by 2H. Evaluate using real polynomials in j.
    a,b=[1],[0]
    for c in shifts:
        k=H*(2*c-1)
        a,b=([x-y for x,y in zip([k*v for v in a]+[0],[0]+[2*v for v in b])],
             [x+y for x,y in zip([k*v for v in b]+[0],[0]+[2*v for v in a])])
    return a,b

H=384
T=125
BITS=1360
OUTPUT_BITS=1100

def vertical_interval(profile,n):
    """Enclose the unreflected infinite contour by a finite trapezoid sum."""
    roots,poles,norm=factors(profile,n)
    # With strip width 1/4, geometric tail and quadrature error together
    # below 1000*C*A0^N * (2^-870 + 2^-804); see PROOF.md.
    A0 = max([len(roots),2]+[abs(k)+2 for k in roots])
    bound = 1000*norm*4**(poles.count(1)+poles.count(0))*A0**len(roots)*(F(1,1<<870)+F(1,1<<804))
    ar,ai=real_at_grid_polys(roots); br,bi=real_at_grid_polys(poles)
    def compress(poly): # discard zero parity coefficients
        return poly[::2]
    ar,br,ai,bi=compress(ar),compress(br),ai[1::2],bi[1::2]
    fac = norm*F(2*H)**(len(poles)-len(roots))
    flo,fhi = exp_step()
    scale = 1<<BITS; out = 1<<OUTPUT_BITS
    rl=rh=scale; total_lo=total_hi=0
    for j in range(H*T+1):
        v=j*j
        aa,bb=evaluate(ar,v),evaluate(br,v)
        cc,dd=evaluate(ai,v),evaluate(bi,v)
        a=aa*bb+v*cc*dd; b=bb*bb+v*dd*dd
        assert b > 0
        # Normalize trapezoid after the loop (fac*pi/2/H)
        multiplicity=1 if j==0 else 2
        a *= multiplicity
        # sech^2(pi*j/H)=4*r^j/(1+r^j)^2. Round to fixed point.
        wl=4*rl*scale*scale//((scale+rl)**2)
        wh=ceildiv(4*rh*scale*scale,(scale+rh)**2)
        if a<0: wl,wh=wh,wl
        total_lo += (a*wl*out)//(b*scale)
        total_hi += ceildiv(a*wh*out,b*scale)
        rl=(rl*flo)//scale; rh=ceildiv(rh*fhi,scale)
    lo=F(total_lo,out)*fac/(2*H); hi=F(total_hi,out)*fac/(2*H)
    pl,ph=pi_enclosure()
    endpoints=[lo*pl,lo*ph,hi*pl,hi*ph]
    return min(endpoints)-bound,max(endpoints)+bound

@lru_cache(maxsize=2)
def zeta_enclosure(s):
    # Euler transform of the alternating eta(s); inner difference is
    # H_j/j (s=2) or (H_j^2+H_j^(2))/(2j) (s=3); both between 0 and 1.
    acc=0; h=F(0); hh=F(0); scale=1<<1200
    for j in range(1,1101):
        h+=F(1,j); hh+=F(1,j*j)
        a=h/j if s==2 else (h*h+hh)/(2*j)
        acc+=(a.numerator*scale)//(a.denominator*(1<<j))
    fac=1-F(1,2**(s-1))
    return F(acc,scale)/fac,(F(acc+1100,scale)+F(1,1<<1100))/fac

def exact_zeta_interval(row):
    lo=hi=row[2]
    for s,c in ((2,row[0]),(3,row[1])):
        if c:
            a,b=zeta_enclosure(s)
            lo+=min(c*a,c*b);hi+=max(c*a,c*b)
    return lo,hi

def rows(quad):
    for profile in PROFILES:
        print(profile, flush=True)
        previous=None
        for n in range(1,9):
            row=barnes_row(profile,n)
            z2,z3,r=row
            z=z2 if z2 else z3
            assert z and z2*z3==0
            assert (z2==0)==profile.endswith('_double')
            if profile=='split_bare':
                assert z2==F(2*(-1)**(n+1),2*n+1)
                lo,hi=exact_zeta_interval(row)
                assert lo*hi>0 and min(abs(lo),abs(hi))>=F(3,16)*abs(z2)
            if profile=='matched_four':
                lo,hi=exact_zeta_interval(row)
                assert lo*hi>0 and min(abs(lo),abs(hi))>=pi_enclosure()[1]/16*abs(z2)
            if previous: assert z*previous[1]!=r*previous[0]
            previous=z,r
            print('n',n,'zeta coefficient',z,'rational term',r,flush=True)
            if quad and n<=2:
                l,h=vertical_interval(profile,n)
                u,v=exact_zeta_interval(row)
                assert l<=v and u<=h and u*v>0
                error=max(abs(l-v),abs(h-u))/min(abs(u),abs(v))
                assert error<F(1,10**100), (profile,n,float(error))
                digits=len(str(error.denominator//error.numerator))-1
                print('independent direct contour, rigorous relative digits >=',digits,flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--quad',action='store_true')
    rows(a.parse_args().quad)
