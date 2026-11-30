// Exact finite Barnes sum evaluated in Z/(p^t), with p-local harmonic scaling.
// Input rows n p t. Output residues of p²A,p²B modulo p^t. No matrix trajectories.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using Z=std::uint64_t;using ZZ=__uint128_t;
struct Local {
 Z p,mod;std::vector<int> val;std::vector<Z> fac,invfac,powers;
 Z mul(Z x,Z y)const{return ZZ(x)*y%mod;}
 Z add(Z x,Z y)const{return (x+y>=mod)?x+y-mod:x+y;}
 Z sub(Z x,Z y)const{return (x<y)?x+mod-y:x-y;}
 Z power(Z x,Z n)const{Z r=1;for(;n;n>>=1,x=mul(x,x))if(n&1)r=mul(r,x);return r;}
 Local(Z prime,int t,int hi):p(prime),mod(1),val(hi+1),fac(hi+1),invfac(hi+1),powers(t+1){
  if(p<3||hi>=p*p||hi>100000)throw std::logic_error("parameter range");
  for(Z j=2;j*j<=p;++j)if(p%j==0)throw std::logic_error("composite");
  for(int j=0;j<t;++j){if(mod>10000000000000000ULL/p)throw std::logic_error("word overflow"); mod*=p;}
  fac[0]=1;for(int i=1;i<=hi;i++){val[i]=val[i-1]+(i%p==0);fac[i]=mul(fac[i-1],i%p?i:i/p);}
  invfac[hi]=power(fac[hi],mod-mod/p-1);
  for(int i=hi;i>=1;i--)invfac[i-1]=mul(invfac[i],i%p?i:i/p);
  powers[0]=1;for(int i=1;i<=t;i++)powers[i]=mul(powers[i-1],p);
 }
 Z bin(int n,int k)const{if(k>n)return 0;int v=val[n]-val[k]-val[n-k];if(v<0)throw std::logic_error("factorial valuation");return mul(mul(fac[n],invfac[k]),mul(invfac[n-k],powers[std::min(v,(int)powers.size()-1)]));}
 Z inv(int j)const{return mul(fac[j-1],invfac[j]);} // inverse of j stripped of its possible factor p
};
std::pair<Z,Z> row(int n,int p,int prec){
 if(n<=0||n>4000||50LL*n>=1LL*p*p)throw std::logic_error("cutoff");
 int N=11*n,e=2*n,d=13*n-1,hi=25*n;Local R(p,prec,hi);
 std::vector<Z> f(N+e+1),cs(N+1),b(N+1),K(2*hi+1),H(hi+1),HH(hi+1),ord(d+1);
 for(int s=-e;s<=N;s++)f[s+e]=R.mul(R.bin(s+9*n,8*n),R.mul(R.bin(s+10*n,8*n),R.bin(s+11*n,8*n)));
 for(int i=1;i<=hi;i++){
   auto u=R.mul(i%p?p:1,R.inv(i));K[hi+i]=u;K[hi-i]=R.sub(0,u);
   H[i]=R.add(H[i-1],u);HH[i]=R.add(HH[i-1],R.mul(u,u));}
 Z A=0,B=0;for(int j=0;j<=N;j++){
   b[j]=R.bin(N,j);if(j%2)b[j]=R.sub(0,b[j]);cs[j]=R.mul(b[j],f[j+e]);
   A=R.add(A,cs[j]);B=R.add(B,R.mul(cs[j],HH[j+e]));}
 for(int s=-e;s<=d-e;s++){
   ZZ pu=0,pv=0;for(int j=0;j<=N;j++) {Z k=K[hi+s-j];pu+=ZZ(b[j])*k;pv+=ZZ(cs[j])*k;}
   // Each accumulation < (N+1)*10^32 <= 10^37 < 2^128.
   Z v=R.sub(R.mul(f[s+e],pu%R.mod),pv%R.mod);
   if(s>=0){Z der=0;for(int u=9;u<=11;u++)der=R.add(der,R.sub(H[s+u*n],H[s+(u-8)*n]));v=R.add(v,R.mul(cs[s],der));}
   ord[s+e]=v;}
 for(int j=0;j<=d;j++){
   Z v=R.mul(ord[0],K[hi+j+1]);B=j%2?R.sub(B,v):R.add(B,v);
   for(int k=0;k<d-j;k++)ord[k]=R.sub(ord[k+1],ord[k]);}
 return {R.mul(A,R.mul(p,p)),B};
}
int main(){int n,p,t;while(std::cin>>n>>p>>t){auto [a,b]=row(n,p,t);std::cout<<a<<" "<<b<<'\n'<<std::flush;}}
