// normalizer-b: independent search for Propositions 4.1 and 4.2 (homology psi of order q = n-1).
// W[i][j] over Z_q, N=n+1 rows (lines through C) / cols (points of a), hole at i==j.
// Plane condition: for rows i<i', {W[i][j]-W[i'][j] : j!=i,i'} = Z_q (and dually columns).
// Each cell = mult*var + add (mod q), or constant.
// mode c3 n k cycles... : r with r psi r^-1 = psi^k, sigma = 3 fixed + given cycles,
//                         normalised c=d=0  =>  W[s i][s j] = k W[i][j].
// mode c4 n : beta commuting, 2 fixed + one q-cycle, normalised.
#include <cstdio>
#include <ctime>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include "idle.h"
using namespace std;
typedef unsigned long long u64;

int q, n, N;
struct Cell { int var, mult, add; };
Cell cell[32][32];
int val[32][32]; bool asg[32][32];
int nv; vector<vector<pair<int,int>>> vcells; vector<vector<int>> vdom; vector<int> vorder;
u64 rmask[32][32], cmask[32][32];   // used differences
long long nodes = 0, nsol = 0, maxsol = -1; int nverified = 0, nbad = 0;
int md(long long x){ x%=q; if(x<0)x+=q; return (int)x; }

struct Undo { u64* p; u64 bit; int i, j; };
vector<Undo> st;

bool place(int i, int j, int v){
    // set cell (i,j)=v, check row pairs and column pairs; push undo
    val[i][j]=v; asg[i][j]=true; st.push_back({nullptr,0,i,j});
    for(int i2=0;i2<N;i2++){ if(i2==i||i2==j||!asg[i2][j]) continue;
        int a=min(i,i2), b=max(i,i2); int d=md(val[a][j]-val[b][j]); u64 bit=1ULL<<d;
        if(rmask[a][b]&bit) return false; rmask[a][b]|=bit; st.push_back({&rmask[a][b],bit,-1,-1}); }
    for(int j2=0;j2<N;j2++){ if(j2==j||j2==i||!asg[i][j2]) continue;
        int a=min(j,j2), b=max(j,j2); int d=md(val[i][a]-val[i][b]); u64 bit=1ULL<<d;
        if(cmask[a][b]&bit) return false; cmask[a][b]|=bit; st.push_back({&cmask[a][b],bit,-1,-1}); }
    return true;
}
void undo_to(size_t s){ while(st.size()>s){ Undo u=st.back(); st.pop_back(); if(u.p) *u.p &= ~u.bit; else asg[u.i][u.j]=false; } }

FILE* solf=nullptr;
bool verify_plane(){
    // points: 0=C, 1..N = p_j, then (i,x) -> 1+N+i*q+x. lines: a, L_i, M_j+t.
    int P = 1+N+N*q; vector<vector<int>> lines;
    { vector<int> L; for(int j=0;j<N;j++) L.push_back(1+j); lines.push_back(L); }
    for(int i=0;i<N;i++){ vector<int> L; L.push_back(0); L.push_back(1+i); for(int x=0;x<q;x++) L.push_back(1+N+i*q+x); lines.push_back(L); }
    for(int j=0;j<N;j++) for(int t=0;t<q;t++){ vector<int> L; L.push_back(1+j);
        for(int i=0;i<N;i++) if(i!=j) L.push_back(1+N+i*q+md(val[i][j]+t)); lines.push_back(L); }
    if((int)lines.size()!=P) return false;
    vector<unsigned char> cnt((size_t)P*P,0);
    for(auto&L:lines){ if((int)L.size()!=n+1) return false;
        for(size_t a=0;a<L.size();a++) for(size_t b=a+1;b<L.size();b++){ int x=L[a],y=L[b]; if(x==y) return false; cnt[(size_t)x*P+y]++; cnt[(size_t)y*P+x]++; } }
    for(int x=0;x<P;x++) for(int y=0;y<P;y++) if(x!=y && cnt[(size_t)x*P+y]!=1) return false;
    return true;
}
void solution(){
    nsol++;
    if(nverified<200){ bool ok=verify_plane(); nverified++; if(!ok) nbad++;
        if(solf && nsol<=20){ fprintf(solf,"sol %lld %s\n",nsol, ok?"PLANE_OK":"BAD");
            for(int i=0;i<N;i++){ for(int j=0;j<N;j++) fprintf(solf,"%3d",i==j?-1:val[i][j]); fprintf(solf,"\n"); } } }
}
void rec(int d){
    nodes++;
    if((nodes & ((1LL<<28)-1))==0){ fprintf(stderr,"nodes %lld depth %d sols %lld\n",nodes,d,nsol); }
    if(maxsol>=0 && nsol>=maxsol) return;
    if(d==(int)vorder.size()){ solution(); return; }
    int v=vorder[d];
    for(int x: vdom[v]){
        size_t s=st.size(); bool ok=true;
        for(auto&c:vcells[v]){ int i=c.first,j=c.second; if(!place(i,j,md((long long)cell[i][j].mult*x+cell[i][j].add))){ok=false;break;} }
        if(ok) rec(d+1);
        undo_to(s);
        if(maxsol>=0 && nsol>=maxsol) return;
    }
}
int main(int argc,char**argv){
    go_idle();
    string mode=argv[1]; n=atoi(argv[2]); q=n-1; N=n+1;
    int norm=1; const char* solname=nullptr;
    for(int a=3;a<argc;a++){ if(!strcmp(argv[a],"nonorm")) norm=0; if(!strncmp(argv[a],"max=",4)) maxsol=atoll(argv[a]+4); if(!strncmp(argv[a],"sol=",4)) solname=argv[a]+4; }
    if(solname) solf=fopen(solname,"w");
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) cell[i][j]={-2,0,0};
    vector<int> forcedZero; // vars
    if(mode=="c3"){
        int k=md(atoi(argv[3])); vector<int> cyc; int nf=3, scale=1; for(int a=4;a<argc;a++){ if(argv[a][0]>='0'&&argv[a][0]<='9') cyc.push_back(atoi(argv[a])); if(!strncmp(argv[a],"F=",2)) nf=atoi(argv[a]+2); if(!strcmp(argv[a],"noscale")) scale=0; }
        // sigma: 0,1,2 fixed; then cycles
        vector<int> sg(N), start(N,-1); for(int i=0;i<nf;i++){sg[i]=i;start[i]=i;}
        int pos=nf; vector<int> cstart; for(int L:cyc){ cstart.push_back(pos); for(int m=0;m<L;m++){ sg[pos+m]=pos+(m+1)%L; start[pos+m]=pos; } pos+=L; }
        if(pos!=N){ fprintf(stderr,"bad cycles\n"); return 1; }
        // orbits of cells; rep: row = cycle start if row in cycle, else col = cycle start (or fixed-fixed)
        bool done[32][32]={};
        vector<pair<int,int>> reps;
        for(int i=0;i<N;i++) for(int j=0;j<N;j++){ if(i==j||done[i][j]) continue;
            // walk orbit from a canonical rep
            int ri=i, rj=j; // find canonical: iterate orbit, pick one with ri==start[ri] && (ri<3 ? rj==start[rj] : true)
            vector<pair<int,int>> orb; int a=i,b=j; do{ orb.push_back({a,b}); a=sg[a]; b=sg[b]; }while(!(a==i&&b==j));
            for(auto&p:orb){ int x=p.first,y=p.second; bool ok = (x>=nf)? (x==start[x]) : (y>=nf? y==start[y] : true); if(ok){ri=x;rj=y;break;} }
            int L=orb.size(); int id=nv++; vcells.push_back({});
            int mult=1, a2=ri, b2=rj; for(int m=0;m<L;m++){ cell[a2][b2]={id,mult,0}; vcells[id].push_back({a2,b2}); done[a2][b2]=true; mult=md((long long)mult*k); a2=sg[a2]; b2=sg[b2]; }
            // closure: k^L x = x
            vector<int> dom; for(int x=0;x<q;x++) if(md((long long)(mult-1)*x)==0) dom.push_back(x);
            vdom.push_back(dom); reps.push_back({ri,rj});
        }
        // normalisation (valid when q prime and k^L=1 on each cycle): row0 at each cycle start =0, cycle-start row at col0 =0, W[1][first cycle start]=1
        if(norm){
            for(int cs: cstart){ int v=cell[0][cs].var; vdom[v]={0}; int v2=cell[cs][0].var; vdom[v2]={0}; }
            if(scale){ int v=cell[1][cstart[0]].var; vdom[v]={1}; }
        }
        bool sym=false; for(int a=3;a<argc;a++) if(!strcmp(argv[a],"sym")) sym=true;
        vector<bool> dead(nv,false);
        if(sym){ // W symmetric (forced under the normalisation)
            for(int v=0;v<nv;v++){ int i=reps[v].first,j=reps[v].second; int v2=cell[j][i].var;
                if(v2==v){ vector<int> nd; for(int x: vdom[v]){ bool ok=true; for(auto&c:vcells[v]){ int a=c.first,b=c.second; if(md((long long)cell[a][b].mult*x)!=md((long long)cell[b][a].mult*x)) ok=false; } if(ok) nd.push_back(x);} vdom[v]=nd; continue; }
                if(v2>v) continue;
                // merge v into v2: cell(a,b) := cell(b,a); domain: x_v = mult(i,j)... rep (i,j) has mult 1, so x_v = mult(j,i)*x_v2
                int mji=cell[j][i].mult; vector<int> nd; for(int y: vdom[v2]){ int xv=md((long long)mji*y); bool ok=false; for(int x: vdom[v]) if(x==xv) ok=true; if(ok) nd.push_back(y);} vdom[v2]=nd;
                for(auto&c:vcells[v]){ int a=c.first,b=c.second; cell[a][b]=cell[b][a]; vcells[v2].push_back({a,b}); }
                vcells[v].clear(); dead[v]=true; }
        }
        // order: F-row vars, then by cycle-start rows in order of column
        vector<int> ord; vector<bool> used(nv,false);
        auto add=[&](int v){ if(!used[v]&&!dead[v]){used[v]=true; ord.push_back(v);} };
        for(int v=0;v<nv;v++) if(reps[v].first<nf && reps[v].second<nf) add(v);
        for(int f=0;f<nf;f++) for(int cs:cstart){ add(cell[f][cs].var); add(cell[cs][f].var); }
        for(int cs:cstart){ for(int j=0;j<N;j++) if(j!=cs) add(cell[cs][j].var); }
        for(int v=0;v<nv;v++) add(v);
        vorder=ord;
        printf("mode c3 n=%d q=%d k=%d cycles",n,q,k); for(int L:cyc) printf(" %d",L); printf(" vars=%d live=%d norm=%d sym=%d\n",nv,(int)ord.size(),norm,(int)sym);
    } else if(mode=="c4r"){
        // reduced: w=0 and g(q-d)=g(d)-d (both forced); vars g(1..(q-1)/2)
        vector<int> vg(q,-1); for(int d=1;2*d<q;d++){ vg[d]=nv++; vcells.push_back({}); vdom.push_back({}); for(int x=0;x<q;x++) vdom[vg[d]].push_back(x); }
        cell[0][1]={-1,0,0}; cell[1][0]={-1,0,0};
        for(int p=0;p<q;p++){ cell[0][2+p]={-1,0,0}; cell[1][2+p]={-1,0,p}; cell[2+p][0]={-1,0,md(-p)}; cell[2+p][1]={-1,0,0};
            for(int p2=0;p2<q;p2++) if(p2!=p){ int d=md(p2-p); int dd = (2*d<q)? d : q-d; int add = (2*d<q)? 0 : md(-dd);
                cell[2+p][2+p2]={vg[dd],1,add}; vcells[vg[dd]].push_back({2+p,2+p2}); } }
        for(int d=1;2*d<q;d++) vorder.push_back(vg[d]);
        printf("mode c4r n=%d q=%d vars=%d\n",n,q,nv);
    } else if(mode=="c4"){
        // indices: 0,1 fixed; 2+p cycle position p in Z_q
        // W[0][1]=0, W[1][0]=w, W[0][p]=0, W[1][p]=p, W[p][0]=-p, W[p][1]=0, W[p][p']=g(p'-p)
        int vw=nv++; vcells.push_back({}); vdom.push_back({});
        vector<int> vg(q,-1); for(int d=1;d<q;d++){ vg[d]=nv++; vcells.push_back({}); vdom.push_back({}); }
        for(int x=0;x<q;x++){ vdom[vw].push_back(x); for(int d=1;d<q;d++) vdom[vg[d]].push_back(x); }
        cell[0][1]={-1,0,0}; cell[1][0]={vw,1,0}; vcells[vw].push_back({1,0});
        for(int p=0;p<q;p++){ cell[0][2+p]={-1,0,0}; cell[1][2+p]={-1,0,p}; cell[2+p][0]={-1,0,md(-p)}; cell[2+p][1]={-1,0,0};
            for(int p2=0;p2<q;p2++) if(p2!=p){ int d=md(p2-p); cell[2+p][2+p2]={vg[d],1,0}; vcells[vg[d]].push_back({2+p,2+p2}); } }
        vorder.push_back(vw);
        // order g(1), g(q-1), g(2), g(q-2), ...
        for(int d=1; d<=q/2; d++){ vorder.push_back(vg[d]); if(q-d!=d) vorder.push_back(vg[q-d]); }
        if(!norm){ // also free the normalised constants? (not implemented; normalisation proven WLOG)
        }
        printf("mode c4 n=%d q=%d vars=%d\n",n,q,nv);
    }
    // place constants
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(i!=j && cell[i][j].var==-1){ if(!place(i,j,md(cell[i][j].add))){ printf("constants inconsistent\n"); printf("nodes 0 solutions 0\n"); return 0; } }
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(i!=j && cell[i][j].var==-2){ fprintf(stderr,"unset cell %d %d\n",i,j); return 1; }
    int probes=0; for(int a=3;a<argc;a++) if(!strncmp(argv[a],"knuth=",6)) probes=atoi(argv[a]+6);
    if(probes){ // Knuth estimate of tree size
        srand(12345); double tot=0; vector<double> lev(vorder.size()+1,0);
        for(int pr=0;pr<probes;pr++){ double w=1; size_t s0=st.size(); tot+=1; lev[0]+=1;
            for(int d=0; d<(int)vorder.size(); d++){ int v=vorder[d]; vector<int> okv;
                for(int x: vdom[v]){ size_t s=st.size(); bool ok=true; for(auto&c:vcells[v]){ int i=c.first,j=c.second; if(!place(i,j,md((long long)cell[i][j].mult*x+cell[i][j].add))){ok=false;break;} } undo_to(s); if(ok) okv.push_back(x); }
                if(okv.empty()) break; w*=okv.size(); tot+=w; lev[d+1]+=w; int x=okv[rand()%okv.size()];
                for(auto&c:vcells[v]){ int i=c.first,j=c.second; place(i,j,md((long long)cell[i][j].mult*x+cell[i][j].add)); } }
            undo_to(s0); }
        printf("knuth estimate nodes %.3e\n", tot/probes); for(size_t d=0; d<lev.size(); d++) if(lev[d]>0) printf(" d%zu %.2e",d,lev[d]/probes); printf("\n"); return 0; }
    rec(0);
    printf("nodes %lld solutions %lld%s verified %d bad %d\n",nodes,nsol,(maxsol>=0&&nsol>=maxsol)?" (capped)":"",nverified,nbad);
    if(solf) fclose(solf);
    return 0;
}
