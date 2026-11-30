"""Exact positive-denominator zeta(2) Barnes rows via a finite Newton recurrence."""
from math import comb, gcd, lcm, prod, isqrt
from fractions import Fraction


def polynomial_action(c, i):
    """Coefficients a[r] of input f[i-r] in (prod_j(T+c[j]) f)[i]."""
    a = [1]
    for shift in c:
        b = [0] * (len(a) + 1)
        for r, v in enumerate(a):
            b[r] += v*(i-r+shift)
            b[r+1] += v*(i-r)
        a = b
    return a


def exact_row(n, lengths=(8,8,8), shifts=(9,10,11), m=11, eta_per=2):
    """General reflected profile, shifts u, N=mn, eta=eta_per*n."""
    N, eta = m*n, eta_per*n
    degree = sum(lengths)*n
    upper = tuple(u*n + 1 for u in shifts)
    lower = tuple((u-L)*n + 1 for u,L in zip(shifts,lengths))
    assert len(shifts)==len(lengths) and all(ell>0 for ell in lower)
    value = prod(comb(u*n,L*n) for u,L in zip(shifts,lengths))
    f = [value]
    for i in range(degree):
        a,b = polynomial_action(upper,i),polynomial_action(lower,i)
        base = sum((a[r]-b[r])*f[i-r] for r in range(min(i,len(a)-1)+1))
        correction = sum(b[r]*f[i+1-r] for r in range(1,min(i+1,len(b)-1)+1))
        answer,rem = divmod(base-correction,b[0])
        assert rem == 0 and answer >= 0
        f.append(answer)
    A = (-1)**N * (f[N] if N<=degree else 0)
    max_index = max(N,degree)+eta
    den = lcm(*range(1,max_index+1))
    w = comb(N+eta,eta)
    # Scale harmonic numbers by den and den²; one exact denominator for all terms.
    h2 = 0
    for j in range(1,eta+1): h2 += (den//j)**2
    first = 0
    alternating = 1
    check_A = 0
    for j in range(N+1):
        term = alternating*value
        check_A += term
        first += term*h2
        if j == N: break
        alternating = -(alternating*(N-j)//(j+1))
        top = prod(j+u for u in upper)
        bottom = prod(j+v for v in lower)
        value = value*top//bottom
        h2 += (den//(eta+j+1))**2
    assert check_A == A
    hdiff = 0
    bcoef = w
    B_num = first*w
    for i in range(N+1,degree+1):
        bcoef = bcoef*(i+eta)//i
        hdiff += den//(i+eta)
        term = (den//(i-N))*hdiff*f[i]*bcoef
        B_num += term if i%2 else -term
    return A, Fraction(B_num, w*den*den)


if __name__=='__main__':
    import sys
    for z in sys.argv[1:]:
        a,b=exact_row(int(z))
        print(z,'A bits',abs(a).bit_length(),'B numerator/denominator bits', b.numerator.bit_length(),b.denominator.bit_length())
