// MPFR gives directed logarithms. GMP half-gcd proposes fractions only.
// Remove an unsupported private interface by substituting any candidate finder:
// every single returned fraction is independently certified by public operations.
#include <gmpxx.h>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <algorithm>
#include <string>
#include <fstream>
#if __has_include(<mpfr.h>)
#include <mpfr.h>
#define HAS_MPFR_H 1
#else
extern "C" {
struct __mpfr_struct {long _mpfr_prec; int _mpfr_sign; long _mpfr_exp; mp_limb_t *_mpfr_d;};
typedef __mpfr_struct mpfr_t[1];
void mpfr_init2(__mpfr_struct*,long);void mpfr_clear(__mpfr_struct*);
int mpfr_set_ui(__mpfr_struct*,unsigned long,int);
int mpfr_const_pi(__mpfr_struct*,int);
int mpfr_mul(__mpfr_struct*,const __mpfr_struct*,const __mpfr_struct*,int);
int mpfr_div_ui(__mpfr_struct*,const __mpfr_struct*,unsigned long,int);
int mpfr_log2(__mpfr_struct*,const __mpfr_struct*,int);
long mpfr_get_z_2exp(mpz_ptr,const __mpfr_struct*);
}
#define MPFR_RNDD 3
#endif
extern "C" {
struct HMat {mp_size_t alloc,n; mp_ptr p[2][2];};
void __gmpn_hgcd_matrix_init(HMat*,mp_size_t,mp_ptr);
mp_size_t __gmpn_hgcd_itch(mp_size_t);
mp_size_t __gmpn_hgcd(mp_ptr,mp_ptr,mp_size_t,HMat*,mp_ptr);
}
mpz_class entry(const HMat&mat,int i,int j){mpz_class x;mpz_import(x.get_mpz_t(),mat.n,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,mat.p[i][j]);return x;}
mpz_class p2(long k){return mpz_class(1)<<k;}
long bits(const mpz_class&x){return mpz_sizeinbase(x.get_mpz_t(),2);}
void require(bool b,const char*s){if(!b)throw std::runtime_error(s);}
// The numerator/denominator product and scaled sum for a block of the
// Amdeberhan--Zeilberger alternating series for zeta(3).
struct Series {mpz_class p,q,t;};
mpz_class fifth(const mpz_class& a){mpz_class r;mpz_pow_ui(r.get_mpz_t(),a.get_mpz_t(),5);return r;}
Series split(long a,long b){
  if(b-a==1){
    mpz_class j=a,Q=fifth(4*j+6);
    return {-fifth(j+1),Q,(205*j*j+250*j+77)*Q};
  }
  long mid=(a+b)/2;auto left=split(a,mid),right=split(mid,b);
  return {left.p*right.p,left.q*right.q,left.t*right.q+left.p*right.t};
}
mpz_class enclosure(long B,int which){
  if(which==3){
    long n=(B+2*bits(mpz_class(B))+70)/10+2; if(n%2)n++;
    auto v=split(0,n);
    mpz_class next=205*mpz_class(n)*n+250*mpz_class(n)+77;
    mpz_class den=64*v.q, lo=(v.t<<B)/den, hi=((v.t+v.p*next)<<B)/den;
    require(lo==hi && v.p>0,"series bracket");
    return lo;
  }
  mpfr_t lo,hi; mpfr_init2(lo,B+128);mpfr_init2(hi,B+128);
  mpz_class e[2];int index=0;
  for(auto x:{lo,hi}){auto dir=index?2:3;
#ifdef HAS_MPFR_H
    auto rnd=static_cast<mpfr_rnd_t>(dir);
#else
    auto rnd=dir;
#endif
    mpfr_const_pi(x,rnd);mpfr_mul(x,x,x,rnd);mpfr_div_ui(x,x,6,rnd);
    mpz_class t;long ex=mpfr_get_z_2exp(t.get_mpz_t(),x);
    require(ex+B<0,"MPFR scaling");e[index++]=t>>(-ex-B);
  }
  mpfr_clear(lo);mpfr_clear(hi);require(e[0]==e[1],"zeta2 bracket");
  return e[0];
}
void small(const mpz_class&a,const mpz_class&d){
  const mpz_class cutoff=p2(64);
  mpz_class n=a, b=d, pp=0, p=1, qq=1, q=0;
  while (b>0){
    mpz_class k=n/b,r=n%b,newp=k*p+pp,newq=k*q+qq;
    if(q>0 && newq>2){
      // q is the previous convergent denominator and newq the next.
      mpz_class start=std::max(mpz_class(2),q), err=abs(q*a-p*d)-cutoff;
      if(start<newq && start<=cutoff){
        require(err>0 && 4*start*start*start*start*start*err*err>d*d,"small best-approximation test");
      }
    }
    if(newq>cutoff)return;
    pp=p;p=newp;qq=q;q=newq;n=b;b=r;
  }
  throw std::runtime_error("too few small convergents");
}
bool slab(const mpz_class&lower,long B,long j,long u,long padding,long& qbits,std::ostream* wit){
  long b=2*u+padding;mpz_class a=lower>>(B-b),d=p2(b);
  long n=mpz_size(a.get_mpz_t());std::vector<mp_limb_t> ap(n),bp(n),data(4*n+32),scratch(__gmpn_hgcd_itch(n)+32);
  mpn_copyi(ap.data(),mpz_limbs_read(a.get_mpz_t()),n);mpn_copyi(bp.data(),mpz_limbs_read(d.get_mpz_t()),mpz_size(d.get_mpz_t()));
  HMat mat;__gmpn_hgcd_matrix_init(&mat,n,data.data());__gmpn_hgcd(ap.data(),bp.data(),n,&mat,scratch.data());
  for(int col=0;col<2;col++){
    mpz_class p=entry(mat,0,col),q=entry(mat,1,col);
    if(q<=p2(u) || 2*bits(q)>5*j || gcd(p,q)!=1)continue;
    mpz_class lo=q*a-p*d,hi=lo+q;
    if((abs(lo)<<(u+1))<d && (abs(hi)<<(u+1))<d){qbits=bits(q);if(wit)*wit<<j<<" "<<u<<" "<<p.get_str(16)<<" "<<q.get_str(16)<<"\n";return true;}
  }
  return false;
}
int main(int argc,char**argv){
 if(argc!=3&&argc!=4)return 2;int a=std::atoi(argv[1]);long top=std::atol(argv[2]),B=2*top+1024;
 require(top>=128 && top<=(1L<<27) && (a==2||a==3),"bad target");
 std::ofstream w;if(argc==4){w.open(argv[3]);require(bool(w),"witness file");}
 mpz_class t=enclosure(B,a);
 small(t>>(B-440),p2(440));long n=0,weak=top;
 for(long j=64;j<top;){long u=std::min(top,j+j/2), qb=0;bool ok=false;
   for(long pad:{50,70,90,120,160,256,384}){if(slab(t,B,j,u,pad,qb,argc==4?&w:nullptr)){ok=true;break;}}
   require(ok,"could not certify fraction");weak=std::min(weak,5*j-2*qb);j=u;++n;
 }
 std::cout<<"base "<<a<<" zeta"<<" up to log2 denominator "<<top<<", certified slabs "<<n<<", minimum doubled size surplus "<<weak<<std::endl;
}
