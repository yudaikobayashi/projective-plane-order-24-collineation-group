// order5-seeds-a: Proposition 4.3, first step: all row-block-0 assignments up to S_{B-1} x| Z_T^{B-1} (and multiplier if g prime).
// Block row 0 = relative difference family in Z_g x Z_T: blocks a_j (j=1..B-1, a_j[0]=0, T entries) and
// a_0 (entries s=1..T-1, a_0[1]=0); for each delta=1..(T-1)/2 the g differences a[s+delta]-a[s] (pairs not touching
// the hole s=0 of a_0) are all distinct.  a_j rotation-lexmin, a_1 < a_2 < ... (strict: equal blocks repeat differences).
// usage: order5-seeds-a n B T out.txt
#include <cstdio>
#include <ctime>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <cstring>
#include "idle.h"
#include <algorithm>
typedef uint32_t u32;
int n,B,T,g; bool ALL=false; std::vector<std::vector<int>> seqs; std::vector<u32> sm[4];
int md(int x){x%=g;return x<0?x+g:x;}
bool isprime(int x){if(x<2)return false;for(int d=2;d*d<=x;d++)if(x%d==0)return false;return true;}
FILE*out; long long leaves=0; int a0[8]; int pick[8]; u32 FULL;
std::vector<int> lst[32];
void dfs(int k,u32*U){
  int D=(T-1)/2;
  if(k==B-1){ for(int d=1;d<=D;d++) if(U[d-1]!=FULL) return;
    int pk[8]; for(int j=0;j<B-1;j++) pk[j]=pick[j]; std::sort(pk,pk+B-1);
    do { leaves++; for(int s=1;s<T;s++) fprintf(out,"%d ",a0[s]); for(int j=0;j<B-1;j++) for(int s=0;s<T;s++) fprintf(out,"%d ",seqs[pk[j]][s]); fprintf(out,"\n"); }
    while(ALL && std::next_permutation(pk,pk+B-1));
    return; }
  int v=__builtin_ctz(~U[0]); // smallest uncovered delta-1 difference: the block covering it is unique
  for(int i: lst[v]){ bool ok=true; for(int d=0;d<D;d++) if(U[d]&sm[d][i]) {ok=false;break;}
    if(!ok) continue; u32 U2[4]; for(int d=0;d<D;d++) U2[d]=U[d]|sm[d][i]; pick[k]=i; dfs(k+1,U2);}
}
int main(int argc,char**argv){
  go_idle(); n=atoi(argv[1]);B=atoi(argv[2]);T=atoi(argv[3]);g=n-1; out=fopen(argv[4],"w"); ALL=(argc>5 && !strcmp(argv[5],"all")); int PART=argc>6?atoi(argv[6]):0, NPART=argc>7?atoi(argv[7]):1; FULL=(g==32)?0xffffffffu:((1u<<g)-1);
  if(T%2==0||B*T!=n+1){printf("need T odd, B*T=n+1\n");return 1;}
  int D=(T-1)/2; std::vector<int> a(T,0);
  // canonical block sequences
  long long tot=1; for(int s=1;s<T;s++) tot*=g;
  for(long long c=0;c<tot;c++){ long long x=c; for(int s=1;s<T;s++){a[s]=x%g;x/=g;}
    bool ok=true; u32 m[4];
    for(int d=1;d<=D&&ok;d++){ m[d-1]=0; for(int s=0;s<T;s++){int v=md(a[(s+d)%T]-a[s]); if(m[d-1]>>v&1){ok=false;break;} m[d-1]|=1u<<v;} }
    if(!ok) continue;
    for(int r=1;r<T&&ok&&!ALL;r++){ for(int s=1;s<T;s++){int b=md(a[(s+r)%T]-a[r]); if(b<a[s]){ok=false;break;} if(b>a[s]) break;} }
    if(!ok) continue;
    seqs.push_back(a); for(int d=0;d<D;d++) sm[d].push_back(m[d]); }
  // lex order of seqs (s=1..T-1, little-endian loop above is not lex) -> sort
  std::vector<int> idx(seqs.size()); for(size_t i=0;i<idx.size();i++) idx[i]=i;
  std::sort(idx.begin(),idx.end(),[&](int x,int y){return seqs[x]<seqs[y];});
  { auto S=seqs; std::vector<u32> M[4]; for(int d=0;d<D;d++) M[d]=sm[d]; for(size_t i=0;i<idx.size();i++){seqs[i]=S[idx[i]]; for(int d=0;d<D;d++) sm[d][i]=M[d][idx[i]];} }
  printf("canonical block sequences: %zu\n",seqs.size()); for(size_t i=0;i<seqs.size();i++) for(int v=0;v<g;v++) if(sm[0][i]>>v&1) lst[v].push_back(i);
  bool mult = isprime(g) && T>=3;
  long long tot0=1; for(int s=2;s<T;s++) tot0*=g; long long n0=0;
  for(long long c=0;c<tot0;c++){ long long x=c; a0[1]=0; for(int s=2;s<T;s++){a0[s]=x%g;x/=g;}
    if(mult && T>=3 && a0[2]>1) continue;
    bool ok=true; u32 U[4];
    for(int d=1;d<=D&&ok;d++){ U[d-1]=0; for(int s=1;s<T;s++){int t=(s+d)%T; if(t==0) continue; int v=md(a0[t]-a0[s]); if(U[d-1]>>v&1){ok=false;break;} U[d-1]|=1u<<v;} }
    if(!ok) continue; n0++; if(n0%NPART!=PART) continue; dfs(0,U); fflush(out); fprintf(stderr,"a0 %lld leaves %lld\n",n0,leaves); }
  printf("n=%d B=%d T=%d a0 choices %lld phase1 leaves %lld (multiplier normalised: %d)\n",n,B,T,n0,leaves,(int)mult);
  fclose(out);
}
