// Piecewise-constant R17-style term and high-packet rules, exact integer geometry.
// Input: k followed by upper zero endpoints, lengths, lower pole endpoints, pole lengths.
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
#include <set>
#include <gmpxx.h>
using namespace std;
using Seg=array<int,3>; using Coord=pair<int,int>; using Sig=map<Coord,int>;
static int fl(int x,int d){return x>=0?x/d:-((-x+d-1)/d);}
static int rem(int a,int b){return a-b*fl(a,b);}
static void change(Sig& m,Coord a,int w){if((m[a]+=w)==0)m.erase(a);}
struct State{int y, count;Sig zero,tail;};
int main(int argc,char**argv){
 int actual_period=argc>1?stoi(argv[1]):-1;
 int k;cin>>k;vector<int>a(k),l(k),b(2),m(2);for(int&z:a)cin>>z;for(int&z:l)cin>>z;for(int&z:b)cin>>z;for(int&z:m)cin>>z;
 vector<int>left(k),right(a);vector<Seg> fam;int maxs=0,mins=0;
 for(int z=0;z<k;z++){left[z]=a[z]-l[z];fam.push_back({left[z],a[z],1});maxs=max(maxs,a[z]);}
 vector<int>d(2);for(int z=0;z<2;z++){d[z]=b[z]+m[z];mins=min(mins,-d[z]);fam.push_back({-d[z],-b[z],-1});}
 sort(left.begin(),left.end());sort(right.begin(),right.end());
 int eta,last;cin>>eta>>last;int cap=*max_element(d.begin(),d.end())+eta;
 int Q=maxs-mins;int e=accumulate(m.begin(),m.end(),0)-accumulate(l.begin(),l.end(),0);if(e!=0)return 1;
 vector<array<mpq_class,4>> H(2*Q+2);
 for(int i=1;i<=(int)H.size()-1;i++)for(int s=1;s<=3;s++)H[i][s]=H[i-1][s]+mpq_class(1,s==1?i:(s==2?i*i:i*i*i));
 // Generate Farey Q, with 0 mandatory as a residue and cap harmonic breakpoints.
 vector<Coord> frac;for(int den=1;den<=Q;den++)for(int num=0;num<=den;num++)if(gcd(den,num)==1)frac.emplace_back(num,den);
 sort(frac.begin(),frac.end(),[](Coord x,Coord y){return x.first*y.second<y.first*x.second;});
 for(size_t fi=0;fi+1<frac.size();fi++){
  auto [n1,d1]=frac[fi];auto [n2,d2]=frac[fi+1];int n=n1+n2,u=d1+d2,dd=2*u,nn=2*n;
  set<int> cuts{0,u};for(auto [A,B,s]:fam){cuts.insert(rem(A*n,u));cuts.insert(rem(B*n,u));}
  vector<int> pp(cuts.begin(),cuts.end());vector<State> states;int minmass=1000; int first=1000;
  int scalar=0;for(int v:m)scalar+=fl(v*n,u);for(int v:l)scalar-=fl(v*n,u);
  for(int i=0;i+1<(int)pp.size();i++)for(int y:{2*pp[i],pp[i]+pp[i+1]}){
   State state{y,0,{},{}};
   for(auto [A,B,s]:fam){
    int lo=s==1?fl(A*nn-y,dd)+1:-fl(y-A*nn,dd),hi=fl(B*nn-y,dd);
    state.count+=s*(hi-lo+1);
    change(state.zero,{0,lo},s);change(state.zero,{0,hi+1},-s);
    if(actual_period<0){change(state.tail,{A,lo},s);change(state.tail,{B,hi+1},-s);}
    else{change(state.tail,{0,A*actual_period+lo},s);change(state.tail,{0,B*actual_period+hi+1},-s);}
   }
   int h=state.count;minmass=min(minmass,h);states.push_back(state);
   for(int J=-y;J<=(*max_element(d.begin(),d.end()))*nn;J+=dd){
    int dubs=0;for(int z=0;z<2;z++)if(b[z]*nn<=J&&J<=d[z]*nn)dubs++;
    if(!dubs)continue;
    int V=scalar+h+dubs,ht=fl(J+eta*nn,dd);
    if(dubs==1){first=min(first,V+3-2*(ht>0));continue;}
    if(ht>0&&V>=first)continue;
    if(ht==0&&V+2>=first)continue;
    mpq_class der(0);
    for(auto [A,B,s]:fam){
     if(s>0)der+=H[fl(J+A*nn,dd)][1]-H[fl(J+B*nn,dd)][1];
     else der+=H[fl(J+B*nn,dd)][1]-H[fl(-A*nn-J,dd)][1];
    }
    first=min(first,V+(ht?int(H[ht][3]+der*H[ht][2]/2==0):3-int(der!=0)));
   }
  }
  int basic=scalar+2+minmass;if(basic<0)return 3;
  int gain[2]={0,0};
  if(minmass==-1)for(int tail=0;tail<=1;tail++)for(int c:pp)if(c!=u)for(int side=0;side<=1;side++){
   // A cutoff at an endpoint or just preceding it. Require algebraic endpoint strictly
   // greater than the lower harmonic anchor when using its predecessor.
   bool ok=tail;
   for(int j=0;j<=last+1&&!ok;j++)if(c+j*u>=eta*n+side && c+j*u<=last*n)ok=true;
   if(!ok)continue;
   Sig ref;bool initialized=false,valid=true,linear=true;
   vector<Sig> zeroes;
   for(const auto& st:states)if(st.count<=0){
    int shift=st.y>2*c||(side&&st.y==2*c);
    Sig sig;const Sig&base=tail?st.tail:st.zero;
    for(auto [z,v]:base)sig[{z.first,z.second+shift}]=v;
    if(st.count==0)zeroes.push_back(sig);
    else if(!initialized){initialized=true;ref=sig;}
    else if(ref!=sig){valid=false;break;}
   }
   if(valid){
    for(Sig sig:zeroes){
     for(auto [z,v]:ref)change(sig,z,-v);
     if(sig.size()!=2){linear=false;break;}
     auto ia=sig.begin();auto ib=next(ia);
     if(ia->second!=1||ib->second!=-1||ia->first.first!=ib->first.first||ia->first.second+1!=ib->first.second){linear=false;break;}
    }
    gain[tail]=max(gain[tail],1+int(linear));
   }
  }
  int head=n*cap<u?0:max(first,basic+gain[0]); cout<<n1<<' '<<d1<<' '<<n2<<' '<<d2<<' '<<head<<' '<<basic+gain[1]<<'\n';
 }
}
