// Fraction-free Newton reconstruction of both Barnes row entries, then exact p-adic orders.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <gmpxx.h>

using Z = mpz_class;
using Base = std::array<long, 3>;
using Row = std::array<long, 4>;

Z bin(unsigned long n, unsigned long k) {
    Z x;
    mpz_bin_uiui(x.get_mpz_t(), n, k);
    return x;
}

Row coefficients(Base shifts, long i) {
    Row a{1,0,0,0};
    int degree=0;
    for (long shift : shifts) {
        Row next{};
        for (int r=0; r<=degree; ++r) {
            next[r] += a[r]*(i-r+shift);
            next[r+1] += a[r]*(i-r);
        }
        a = next;
        ++degree;
    }
    return a;
}

void require(bool ok) {
    if (!ok) throw std::logic_error("exact row consistency assertion failed");
}

long valuation(const Z& x, int p) {
    require(x!=0);
    Z copy, pr(p);
    return static_cast<long>(mpz_remove(copy.get_mpz_t(), x.get_mpz_t(), pr.get_mpz_t()));
}

void row(int n, bool export_row) {
    // At this cap |i|+max(shift)<=35001. Every coefficient <=8*35001^3 fits a signed 64-bit long.
    require(n>=1 && n<=1000 && sizeof(long)>=8);
    const int N=11*n, deg=24*n, eta=2*n, max=26*n;
    Base upper{9*n+1,10*n+1,11*n+1},lower{n+1,2*n+1,3*n+1};
    Z value=bin(9*n,8*n)*bin(10*n,8*n)*bin(11*n,8*n);
    Z den=1,raw=1;
    for (int i=1;i<=max;++i) {
        mpz_lcm_ui(den.get_mpz_t(),den.get_mpz_t(),i);
        if(i==12*n || i==13*n) raw*=den;
    }
    Z unit=bin(N+eta,eta), common=unit*den*den;
    Z h2=0;
    for(int i=1;i<=eta;++i){Z d=den/i; h2+=d*d;}
    Z first=0,alternate=1,checker=0;
    for(int j=0;j<=N;++j) {
        Z term=alternate*value;
        checker+=term;
        first+=term*h2;
        if(j==N) break;
        alternate*=-(N-j);
        mpz_divexact_ui(alternate.get_mpz_t(),alternate.get_mpz_t(),j+1);
        for(auto c:upper) value*=(j+c);
        for(auto c:lower) mpz_divexact_ui(value.get_mpz_t(),value.get_mpz_t(),j+c);
        Z d=den/(eta+j+1);
        h2+=d*d;
    }
    Z A=0,Bnum=first*unit,hdiff=0,bcoef=unit;
    std::array<Z,4> f{bin(9*n,8*n)*bin(10*n,8*n)*bin(11*n,8*n),0,0,0};
    for(int i=0;i<deg;++i) {
        Row a=coefficients(upper,i), b=coefficients(lower,i);
        Z next=0;
        for(int r=0;r<=std::min(i,3);++r) next += (a[r]-b[r])*f[r];
        for(int r=1;r<=std::min(i+1,3);++r) next -= b[r]*f[r-1];
        require(mpz_divisible_ui_p(next.get_mpz_t(),b[0]) && next>=0);
        mpz_divexact_ui(next.get_mpz_t(),next.get_mpz_t(),b[0]);
        for(int j=3;j>0;j--) f[j]=std::move(f[j-1]);
        f[0]=std::move(next);
        const int t=i+1;
        if(t==N){A=f[0];if(N%2)A=-A;}
        if(t>N) {
            bcoef*=(t+eta);
            mpz_divexact_ui(bcoef.get_mpz_t(),bcoef.get_mpz_t(),t);
            hdiff+=den/(t+eta);
            Z term=(den/(t-N))*f[0]*bcoef*hdiff;
            Bnum+= (t%2 ? term : -term);
        }
    }
    require(checker==A);
    A*=raw; Bnum*=raw;
    require(mpz_divisible_p(Bnum.get_mpz_t(),common.get_mpz_t()));
    Z B;
    mpz_divexact(B.get_mpz_t(), Bnum.get_mpz_t(), common.get_mpz_t());
    if(export_row){std::cout<<n<<" "<<A<<" "<<B<<"\n";return;}
    std::vector<bool> composite(8*n+1,false);
    for(int p=2;p<=8*n;++p) if(!composite[p]){
        for(int j=p*p;j<=8*n;j+=p)composite[j]=true;
        if(p<=n || p*p<=50*n)continue;
        bool hit=(8*n>p && 13*n<2*p) || (9*n>2*p && 13*n<3*p) || (10*n>3*p && 13*n<4*p) ||
            (8*n>3*p && 13*n<5*p) || (9*n>4*p && 13*n<6*p) || (9*n>8*p && 13*n<12*p);
        if(hit) std::cout<<n<<" "<<p<<" "<<valuation(A,p)<<" "<<valuation(B,p)<<"\n";
    }
}
int main(int argc,char**argv){
 require(argc==3||argc==4);
 for(int n=std::atoi(argv[1]);n<=std::atoi(argv[2]);++n)row(n,argc==4);
}
