// Integer sieve and rigorous simultaneous prime costs for the zeta(2) carry and the six periodic shells (every period).
// Outputs a bound log D_n/n for n in [lo,10^10); uses 128 bit scaled products.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <utility>
#include <string>
using U=uint64_t; using I=__int128_t; using Fr=std::pair<U,U>;
constexpr U Q=U(1)<<28, limit=1<<27;
std::vector<U> blocks; std::vector<uint16_t> residual;
U root(U x){U r=std::sqrt((long double)x);while((r+1)*(r+1)<=x)++r;while(r*r>x)--r;return r;}
U log_mant(U a,U b){// lower log(a/b), 1<=a/b<=2.
 U z=(a-b)*Q/(a+b),s0=z, sq=z*z/Q, ans=0;
 for(U i=0;i<12;++i){ans+=2*s0/(2*i+1);s0=s0*sq/Q;}
 return ans;
}
void build(){
 std::vector<bool> pp(limit+1,true);
 pp[0]=pp[1]=false;for(U p=2;p*p<=limit;++p)if(pp[p])for(U j=p*p;j<=limit;j+=p)pp[j]=false;
 U ln2=log_mant(2,1);blocks.resize(limit/32+1);residual.resize(limit+1);U s=0;
 for(U x=1;x<=limit;++x){if(pp[x]){unsigned k=63-__builtin_clzll(x);s+=k*ln2+log_mant(x,1ULL<<k);}if(x%32==0)blocks[x/32]=s; U diff=(s-blocks[x/32])>>21; if(diff>=65536)std::abort(); residual[x]=diff;}
}
I lower(U x){// logarithms multiplied by Q
 if(x<=limit)return blocks[x/32]+(U(residual[x])<<21);
 return I(Q)*x-(I(Q)*x+49999999)/50000000-I(Q)*(237*(root(x)+1)+99)/100-12*Q;
}
I upper(U x){
 if(x<=limit)return lower(x)+(U(1)<<21)+I(1000)*x; // rigorous single prime log error <1000/Q
 return I(Q)*x+(I(Q)*x+49999999)/50000000;
}
I psi(U x){
 // For all x>=11. Full support theta through a sieve on small arguments.
 I cand=I(Q)*(x+root(x)+12)+(I(Q)*x+49999999)/50000000;
 if(x>limit)return cand;
 I v=upper(x);
 for(U j=2;(U(1)<<j)<=x;++j){
  U y=static_cast<U>(std::pow((long double)x,1.0L/j));auto fit=[&](U t){U w=1;for(U k=0;k<j;++k){if(w>x/t)return false;w*=t;}return true;};
  while(fit(y+1))++y;while(!fit(y))--y;v+=upper(y);
 }
 return std::min(cand,v);
}
std::vector<std::pair<Fr,Fr>> cells; bool joint=false, both=false;
I cost(U l,U h,U K){
 I c=psi(12*h)+psi(13*h);
 U cutoff=std::max<U>(60,root(50*h));
 for(auto [a,b]:cells) for(U j=0;j<K;++j){
  U right=(l*a.second-1)/(j*a.second+a.first),left=h*b.second/(j*b.second+b.first);
  if(right<=cutoff)break;left=std::max(cutoff,left);if(right<=left)continue;
  c-=std::max(I(0),lower(right)-upper(left));
 }
 return c;
}
int main(int ac,char**av){
 if(ac!=5&&ac!=6)return 2; joint=(ac==6);both=joint&&std::string(av[5])=="both";
 U start=std::strtoull(av[1],0,10), end=std::strtoull(av[2],0,10), cap=std::atoi(av[3]), K=std::atoi(av[4]);
 // cap in 1e-4 units. Bound integer products in this execution.
 if(start<1000||end>1000000000000ULL||K>10000||cap<100000||cap>180000||start>=end)return 2;
 U x,y,v,w;while(std::cin>>x>>y>>v>>w){if(!x||!y||!v||!w||x>500||y>500||v>500||w>500)return 2;cells.push_back({{x,y},{v,w}});}if(cells.empty()||cells.size()>1000)return 2;
 build();U steps=0, worst=0,zero=0, width=128;
 for(U l=start;l<end;){
   U h=std::min(end-1,l+std::min(l/125,width+width/4+1));
   I c;
   while(true){c=cost(l,h,K);if(c*10000<I(l)*Q*cap)break;
    if(h==l){std::cout<<"failed n "<<l<<" rate(1e-6) "<<U(c*1000000/(I(l)*Q))<<std::endl;return 1;}h=(h+l)/2;}
   worst=std::max(worst,U((c*1000000+I(l)*Q-1)/(I(l)*Q)));zero+=(h==l);steps++;width=h-l+1;l=h+1;
 }
 std::cout<<"covered "<<start<<" through "<<end-1<<" chambers "<<cells.size()<<" j<K "<<K<<" intervals "<<steps<<" singletons "<<zero<<" max upper(1e-6) "<<worst<<std::endl;
}
