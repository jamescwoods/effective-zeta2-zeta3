"""Compute exact local valuations independently from finite Barnes rational rows.

All operations are modular images of rational numbers with p-integral
scaled denominators. This avoids large Fraction denominators at n>100.
"""
from math import comb, prod, isqrt
from fractions import Fraction as F
from periodic import certificate

def vp_res(value,p):
    if value==0: raise ArithmeticError('increase precision')
    v=0
    while value%p==0: v+=1;value//=p
    return v

def row_mod(n,p,precision=7):
    assert p*p>50*n and n>0 and p>2 and all(p%d for d in range(2,isqrt(p)+1))
    mod=p**precision;N=11*n;eta=2*n;deg=13*n-1
    def pmult(a):
        # p/a is integral at p since 0<|a|<p^2.
        assert 0<abs(a)<p*p
        if a%p==0: return pow(a//p,-1,mod)
        return p*pow(a,-1,mod)%mod
    # Ordinates F(z), exact integer binomials mapped into the local ring.
    def evaluate(z):return prod(comb(z+u*n,8*n) for u in (9,10,11))%mod
    fs=[evaluate(j) for j in range(N+1)];betas=[(-1)**(j%2)*comb(N,j)%mod for j in range(N+1)]
    cs=[u*v%mod for u,v in zip(fs,betas)]; A=sum(cs)%mod
    limit=25*n; inv=[0]+[pmult(j) for j in range(1,limit+1)]
    H=[0];H2=[0]
    for j in range(1,limit+1): H.append((H[-1]+inv[j])%mod);H2.append((H2[-1]+inv[j]**2)%mod)
    # First term of p^2 B is the p^2-scaled harmonic sum.
    B=sum(c*H2[j+eta] for j,c in enumerate(cs))%mod
    ordinates=[]
    signed= [0]+inv[1:]+[-v for v in inv[:0:-1]] # list accepts negative indices
    for s in range(-eta,deg+1-eta):
        f=fs[s] if s>=0 else evaluate(s)
        # pW(s)=sum_j beta_j*(F(s)-F(j))*p/(s-j), with derivative at s=j.
        # Use p beta_j f - p c_j and two scalar dot products, skipping s=j via inv[0]=0.
        v=0
        if s>=0:
            v=cs[s]*sum(H[s+u*n]-H[s+(u-8)*n] for u in (9,10,11))
        for j in range(N+1): v+=(f*betas[j]%mod-cs[j])*signed[s-j]
        ordinates.append(v%mod)
    for k in range(deg+1):
        B=(B+(-1)**(k%2)*ordinates[0]*inv[k+1])%mod
        ordinates=[(v-u)%mod for u,v in zip(ordinates,ordinates[1:])]
    return p*p*A%mod,B

SAMPLES=[(3,23),(7,31),(7,23),(23,61),(13,29),(42,47),
         (69,61),(82,67),(95,73),(98,71),(106,73),(115,79),(184,97)]

def run():
    for n,p in SAMPLES:
        x=F(n%p,p);h,hit,_=certificate(x);assert hit and p<=12*n
        v=tuple(vp_res(i,p) for i in row_mod(n,p))
        print(f'n {n:3} p {p:2} phase {str(x):6} phi {h} exact valuations {v}',flush=True)
        assert min(v)>=h+1
if __name__=='__main__':run()
