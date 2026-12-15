// Experimental sieve for simple-pole families in the sextic CY mirror.
// g++ -O3 -std=c++17 -fopenmp scan6.cpp -o ...; ./scan6 29 <patterns6.dat
#include <cstdio>
#include <array>
#include <algorithm>
#include <string>
#include <iostream>
#include <map>
#include <vector>
#include <omp.h>
using namespace std;
using Exp = array<int,6>;
using Pol = array<int,7>;
struct Tot {
  int count=0,pos=0,neg=0,hit=0,critical=0,lower=0,sing=0,other=0;
  int first=0,many=0,at=0;
  void add(const Tot&b){
    count+=b.count;pos+=b.pos;neg+=b.neg;hit+=b.hit;critical+=b.critical;lower+=b.lower;
    other+=b.other;sing+=b.sing;if(!first)first=b.first;
    many|=b.many||(b.first&&first!=b.first);
    at=max(at,b.at);
  }
};
int p,invp[256],legendre[256],tar,tar2,tar3;
unsigned char reductions[2*65536+1];
const unsigned char *modtable=reductions+65536;
vector<Exp> es,pats;
map<Exp,int> eindex;
int index_e(const Exp &e){
  if(eindex.count(e))return eindex[e];
  int r=es.size();es.push_back(e);eindex[e]=r;return r;
}
inline int modp(int n){return modtable[n];}
template<int M,int N> int rankmat(int (&a)[M][N], int* rel=nullptr){
 // Eliminate columns of a matrix whose rows are vectors, looking for a last-row relation.
 int piv[M],perm[M];for(int i=0;i<M;i++)perm[i]=i;
 int r=0;
 for(int j=0;j<N&&r<M;j++){
    int k=r;
    for(;k<M;k++) if(a[perm[k]][j])break;
    if(k==M)continue;
    swap(perm[r],perm[k]);
    auto &u=a[perm[r]];
    int inv=invp[u[j]];
    for(int l=j+1;l<N;l++)u[l]=modp(inv*u[l]);
    if(rel&&r==N-1)return N;
    for(int i=r+1;i<M;i++){
      auto &v=a[perm[i]];
      int t=v[j];
      if(!t)continue;
      for(int l=j+1;l<N;l++)v[l]=modp(v[l]-t*u[l]);
    }
    piv[r++]=j;
 }
 if(rel&&r==N-1){
    fill(rel,rel+N,0);rel[N-1]=1;
    for(int i=r-1;i>=0;i--){
        int j=piv[i]; if(j!=i){rel[N-1]=0;break;}
        auto&u=a[perm[i]];int s=0;
        for(int l=j+1;l<N;l++)s-=u[l]*rel[l];
        rel[j]=modp(s);
    }
 }
 return r;
}
inline Pol poly(const Exp&e,int *roots){
 Pol a{};a[0]=1;int n=0;
 for(int i=0;i<6;i++)if(i!=2){
    for(int j=0;j<e[i];j++){
        ++n;
        for(int k=n;k>=1;k--)a[k]=modp(a[k-1]-a[k]*roots[i]);
        a[0]=modp(-a[0]*roots[i]);
    }
 }
 return a;
}
int critical(const Exp& ids, const int *c, const vector<Pol> &ps,int *roots){
 int jac[8][8]={};
 for(int i=0;i<6;++i){
   auto& f=ps[ids[i]];auto&e=es[ids[i]];
   if(i<5){for(int j=0;j<7;++j) jac[j][i]=modp(c[i]*f[j]);jac[7][i]=(i==4?2:1);}
   for(int l=3;l<6;++l)if(e[l]){
      int k=0;
      for(int j=5;j>=0;--j){
        k=modp(f[j+1]+roots[l]*k);
        jac[j][l+2]=modp(jac[j][l+2]-modp(c[i]*e[l])*k);
      }
   }
 }
 return rankmat(jac)<8;
}
int main(int argc,char**argv){
 if(argc<2)return 2;
 p=atoi(argv[1]); if(p<11||p>97)return 3;
 for(int i=1;i<p;i++){legendre[i]=-1;for(int j=1;j<p;j++)if((i*j)%p==1)invp[i]=j;}
 for(int i=1;i<p;i++)legendre[(i*i)%p]=1;
 for(int i=-65536;i<=65536;++i)reductions[i+65536]=(i%p+p)%p;
 tar=modp(-5971968000LL%p);tar2=modp(-65536);tar3=modp(250000%p);
 string s;
 while(cin>>s){
   Exp ids={};for(int i=0;i<5;i++){
     Exp e;for(int j=0;j<6;j++)e[j]=s[6*i+j]-'0';
     ids[i]=index_e(e);
   }
   ids[5]=index_e({1,1,1,1,1,1});pats.push_back(ids);
 }
 vector<Tot> stats(pats.size());
 double now=omp_get_wtime();
 #pragma omp parallel
 {
   vector<Pol> ps(es.size());
   vector<Tot> loc(pats.size());
   #pragma omp for schedule(dynamic)
   for(int x=2;x<p;++x)for(int y=2;y<p;++y)if(y!=x)for(int z=2;z<p;++z)if(z!=x&&z!=y){
     int roots[6]={0,1,0,x,y,z};
     for(size_t i=0;i<es.size();i++)ps[i]=poly(es[i],roots);
     for(size_t i=0;i<pats.size();i++){
        auto &id=pats[i];auto &r=loc[i];int a[7][6];int c[6];
        for(int j=0;j<6;j++)for(int k=0;k<7;k++)a[k][j]=ps[id[j]][k];
        int rk=rankmat(a,c);
        if(rk==6)continue;
        if(rk<5){r.lower++;continue;}
        int u=1;
        for(int j=0;j<6;j++)u=(u*c[j])%p;
        if(!u)continue;
        u=(u*c[4])%p; // D is last, so the coefficients are -c[0..4], total weight 6.
        ++r.count;
        if(!r.first)r.first=u;
        if(r.first!=u)r.many=1;
        int w=modp(modp(u*tar-1)*u);
        if(legendre[w]>0)++r.pos;
        if(legendre[w]<0)++r.neg;
        if(!w){
          r.hit++;
          if(critical(id,c,ps,roots)){
             ++r.critical;
             r.at=max(r.at,1000000*x+1000*y+z);
          }
        }else if((u*tar2%p==1||u*tar3%p==1)&&critical(id,c,ps,roots))r.other++;
     }
   }
   #pragma omp critical
   for(size_t i=0;i<loc.size();i++)stats[i].add(loc[i]);
 }
 for(auto&r:stats)
    printf("%d %d %d %d %d %d %d %d %d\n",r.count,r.pos,r.neg,r.hit,r.critical,r.lower,r.other,r.many,r.at);
 fprintf(stderr,"%zd patterns, p=%d, %.2fs\n",pats.size(),p,omp_get_wtime()-now);
}
