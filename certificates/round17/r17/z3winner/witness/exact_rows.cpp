// Independent whole-row verification at ALL witness indices, using exact integer accumulators.
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <map>
#include <sstream>
#include <fstream>
#include <string>
#include <stdexcept>
using namespace std;using Z=mpz_class;using Q=mpq_class;
struct Check{int g,p,h;Z x,y;};
Z fac(int n){Z z;mpz_fac_ui(z.get_mpz_t(),n);return z;}
Q rat(const Z&a,const Z&b){Q q(a,b);q.canonicalize();return q;}
Z integral(const Q&x){if(x.get_den()!=1)throw runtime_error("nonintegral residue");return x.get_num();}
Z positive_mod(const Z&x,const Z&m){Z z;mpz_mod(z.get_mpz_t(),x.get_mpz_t(),m.get_mpz_t());return z;}
Z power(int b,int e){Z z;mpz_ui_pow_ui(z.get_mpz_t(),b,e);return z;}
void verify_at(int n, const vector<Check>&tests){
 Z d=1;int limit=40*n;vector<bool> composite(limit+1,false);
 for(int p=2;p<=limit;p++)if(!composite[p]){
   int v=p;while(v<=limit/p)v*=p;d*=v;
   for(int t=2*p;t<=limit;t+=p)composite[t]=true;
 }
 vector<Z> h1(limit+1),h2(25*n+1),h3(25*n+1);
 for(int j=1;j<=limit;j++){Z v=d/j;h1[j]=h1[j-1]+v;
 if(j<=25*n){Z square=v*v;h2[j]=h2[j-1]+square;h3[j]=h3[j-1]+square*v;}}
 Z A=0,B=0,S=0;int start=2*n,end=23*n;
 Q lead=rat(fac(19*n)*fac(20*n),fac(13*n)*fac(13*n)*fac(13*n));
 for(int u:{0,2,4})lead*=rat(fac(start+(13+u)*n),fac(start+u*n));
 lead*=rat(fac(n-1),fac(19*n)*fac(21*n));
 for(int j=start;j<=end;j++){
   int parity=39*n,ord=0;Z ell=0;
   for(auto v:{pair<int,int>{2*n,21*n},{3*n,23*n}}){auto [lo,hi]=v;
    if(j>hi)parity+=hi-lo+1;else if(j>=lo){ord++;parity+=j-lo;ell+=h1[j-lo]-h1[hi-j];}}
   Z deriv; 
   if(ord==1)deriv=integral(d*lead);
   else if(ord==2){Z a=integral(lead);if(parity%2)a=-a;A+=a;
       for(int i:{0,2,4})ell+=h1[j+i*n]-h1[j+(i+13)*n];deriv=integral(lead)*ell;
       B+=2*a*h3[j+2*n];
   }else throw runtime_error("invalid pole");
   if(parity%2)deriv=-deriv;S+=deriv;B+=deriv*h2[j+2*n];
   if(j<end){Z num=1,den=1;
    for(int u:{0,2,4}){num*=j+(13+u)*n+1;den*=j+u*n+1;}
    for(auto v:{pair<int,int>{2*n,21*n},{3*n,23*n}}){auto [lo,hi]=v;
     if(j<lo-1){num*=hi-j;den*=lo-j-1;}else if(j==lo-1)num*=hi-j;
     else if(j<hi){num*=hi-j;den*=j+1-lo;}else if(j==hi)den*=hi+1-lo;
     else{num*=j-hi;den*=j+1-lo;}}
    lead*=rat(num,den);
   }
 }
 if(S!=0)throw runtime_error("sum of simple residues");
 for(auto c:tests){Z md=power(c.p,c.h),pg=power(c.p,c.g);
    if(!mpz_divisible_ui_p(d.get_mpz_t(),c.p))throw runtime_error("missing prime");
    Z u=d/c.p;u=u*u*u;Z inv;
    if(!mpz_invert(inv.get_mpz_t(),u.get_mpz_t(),md.get_mpz_t()))throw runtime_error("extra prime power");
    if(positive_mod(A*power(c.p,3),md)!=c.x*pg||positive_mod(B*inv,md)!=c.y*pg)throw runtime_error("global row disagrees with local modular row");
 }
}
int main(int argc,char**argv){if(argc!=2)return 2;ifstream input(argv[1]);if(!input)return 3;
 string line;getline(input,line);map<int,vector<Check>> byn;size_t nrows=0;
 while(getline(input,line)){istringstream f(line);int ss,g,n,p,h;string l,r;Z x,y;
 if(!(f>>ss>>l>>r>>g>>n>>p>>h>>x>>y))throw runtime_error("malformed");
 byn[n].push_back({g,p,h,x,y});nrows++;}
 for(auto& [n,v]:byn)verify_at(n,v);
 cout<<"Full exact integer reconstruction: "<<byn.size()<<" distinct indices, "<<nrows<<" prime witnesses.\n";
}
