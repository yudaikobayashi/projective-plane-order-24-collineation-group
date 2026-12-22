// order5-seeds-b: second enumeration of row block 0 (Proposition 4.3) for psi commuting with tau of order 5 (n=24): a0=(.,0,1,1,0),
// four 5-tuples a (a[0]=0). delta=1 and delta=2 differences together with those of a0 must each be Z_23.
// Rotation is fixed by asking that the block covering the smallest uncovered delta-1 difference has it as a[1]-a[0].
#include <cstdio>
#include <vector>
#include <algorithm>
#include <array>
#include "idle.h"
typedef unsigned u; const int g=23; typedef std::array<int,5> A; struct B{A a;u m1,m2;};
std::vector<B> by[23]; std::vector<A> pick; std::vector<std::vector<A>> res; long long nodes=0;
int md(int x){x%=g;return x<0?x+g:x;}
void rec(u U1,u U2){ nodes++; if(pick.size()==4){ res.push_back(pick); return; }
  int v=__builtin_ctz(~U1); for(auto&b:by[v]) if(!(b.m1&U1)&&!(b.m2&U2)){ pick.push_back(b.a); rec(U1|b.m1,U2|b.m2); pick.pop_back(); } }
int main(){ go_idle(); for(int c=0;c<g*g*g*g;c++){ A a={0,c%g,c/g%g,c/g/g%g,c/g/g/g}; u m1=0,m2=0; bool ok=true;
    for(int s=0;s<5&&ok;s++){ u x=1u<<md(a[(s+1)%5]-a[s]),y=1u<<md(a[(s+2)%5]-a[s]); if((m1&x)||(m2&y)) ok=false; m1|=x;m2|=y; }
    if(ok) by[md(a[1])].push_back({a,m1,m2}); }
  int a0[5]={-1,0,1,1,0}; u U1=0,U2=0; for(int s=1;s<4;s++) U1|=1u<<md(a0[s+1]-a0[s]);
  for(int s=1;s<5;s++){ int t=(s+2)%5; if(t) U2|=1u<<md(a0[t]-a0[s]); }
  rec(U1,U2);
  std::vector<std::vector<A>> out; for(auto r:res){ for(auto&a:r){ A best=a; for(int q=1;q<5;q++){ A b; for(int s=0;s<5;s++) b[s]=md(a[(s+q)%5]-a[q]); best=std::min(best,b);} a=best;} std::sort(r.begin(),r.end()); out.push_back(r);} std::sort(out.begin(),out.end());
  for(auto&r:out){ printf("0 1 1 0 "); for(auto&a:r) for(int x:a) printf("%d ",x); printf("\n"); }
  fprintf(stderr,"seeds %zu nodes %lld popcounts %d %d\n",out.size(),nodes,__builtin_popcount(U1),__builtin_popcount(U2)); }
