// centralizer-23: Proposition 4.2. psi (homology, order q=n-1) commuting with beta of order q outside <psi>.
// V = {Y} u Z_q, c(Y,p)=p, c(p,p+d)=g(d)+p, symmetry g(d)=g(-d)+d. Unknown g(1..(q-1)/2).
// usage: centralizer-23 q     (q an odd prime)
#include <cstdio>
#include <cstdlib>
#include "idle.h"
int q,h; int g[64]; long long nodes,sols;
int md(int x){x%=q;return x<0?x+q:x;}
// c(0,x)-c(e,x) for x=p: g(x)-(g(x-e)+e); x=Y: 0-e. All must be distinct and non-zero.
bool ok(){
  unsigned long long m=1; for(int d=1;d<q;d++) if(g[d]>=0){ if(m>>g[d]&1) return false; m|=1ull<<g[d]; } // row 0 (c(0,Y)=0)
  for(int e=1;e<=h;e++){ unsigned long long u=1|(1ull<<md(-e));
    for(int x=1;x<q;x++) if(x!=e){ int a=g[x],b=g[md(x-e)]; if(a<0||b<0) continue; int v=md(a-b-e); if(u>>v&1) return false; u|=1ull<<v; } }
  // row Y vs row 0: c(Y,x)-c(0,x)=x-g(x), distinct non-zero
  unsigned long long u=1; for(int x=1;x<q;x++) if(g[x]>=0){ int v=md(x-g[x]); if(u>>v&1) return false; u|=1ull<<v; }
  return true; }
void rec(int d){ nodes++; if(d>h){ sols++; return; }
  for(int v=0;v<q;v++){ g[d]=v; g[q-d]=md(v-d); if(ok()) rec(d+1); } g[d]=g[q-d]=-1; }
int main(int c,char**a){ go_idle(); q=atoi(a[1]); h=(q-1)/2; for(int i=0;i<64;i++) g[i]=-1; rec(1); printf("q=%d nodes=%lld solutions=%lld\n",q,nodes,sols); }
