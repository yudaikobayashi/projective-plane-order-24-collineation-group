# Independent check of phase 2 by SAT (written from the problem statement, not from the C++ code).
# Orbit variables X[o][v]: o = (i,j,s) = value of cell ((i,t),(j,t+s)) for every t (tau-invariance), v in Z_g.
# Row pairs: for every d exactly one column with W[r][c]-W[r'][c] = d (AMO + ALO over auxiliary D);
# same for column pairs.  Normalisation + one phase-1 leaf (row block 0) as unit clauses.
# usage: order5-cnf.py n B T leaves.txt leaf_index out.cnf
import sys
n,B,T=map(int,sys.argv[1:4]); g=n-1; V=n+1
leaf=None
for k,line in enumerate(open(sys.argv[4])):
    if k==int(sys.argv[5]): leaf=list(map(int,line.split())); break
orbs={}; nv=0
def newv():
    global nv; nv+=1; return nv
X={}
for i in range(B):
    for j in range(B):
        for s in range(T):
            if i==j and s==0: continue
            X[(i,j,s)]=[newv() for _ in range(g)]
cl=[]
for o,vs in X.items():
    cl.append(vs[:])
    for a in range(g):
        for b in range(a+1,g): cl.append([-vs[a],-vs[b]])
def fix(o,v): cl.append([X[o][v%g]])
for i in range(1,B): fix((i,0,0),0)
for j in range(1,B): fix((0,j,0),0)
fix((0,0,1),0)
if leaf is not None:
    for s in range(2,T): fix((0,0,s),leaf[s-1])
    for j in range(1,B):
        for s in range(1,T): fix((0,j,s),leaf[T-1+(j-1)*T+s])
def cell(r,c):
    i,t=divmod(r,T); j,u=divmod(c,T)
    if i==j and t==u: return None
    return X[(i,j,(u-t)%T)]
def exactly_one_diff(pairs):
    # pairs: list of (varsA, varsB) for positions; for each d exactly one position with A-B=d
    D=[[newv() for _ in range(g)] for _ in pairs]
    for p,(A,Bv) in enumerate(pairs):
        for d in range(g):
            for v in range(g): cl.append([-A[v],-Bv[(v-d)%g],D[p][d]])
    for d in range(g):
        col=[D[p][d] for p in range(len(pairs))]
        cl.append(col[:])
        for a in range(len(col)):
            for b in range(a+1,len(col)): cl.append([-col[a],-col[b]])
for i in range(B):
    r=i*T
    for r2 in range(V):
        if r2==r: continue
        pairs=[(cell(r,c),cell(r2,c)) for c in range(V) if cell(r,c) and cell(r2,c)]
        assert len(pairs)==g
        exactly_one_diff(pairs)
for j in range(B):
    c=j*T
    for c2 in range(V):
        if c2==c: continue
        pairs=[(cell(r,c),cell(r,c2)) for r in range(V) if cell(r,c) and cell(r,c2)]
        assert len(pairs)==g
        exactly_one_diff(pairs)
if len(sys.argv)>7 and sys.argv[7]=="sym":
    # lemma (paper, proof of Proposition 4.3): for g odd the normalised W satisfies phi[i][j][s] = phi[j][i][-s]
    for (i,j,s),vs in X.items():
        o2=(j,i,(-s)%T)
        if o2<=(i,j,s): continue
        for v in range(g): cl.append([-vs[v],X[o2][v]]); cl.append([vs[v],-X[o2][v]])
with open(sys.argv[6],"w") as f:
    f.write(f"p cnf {nv} {len(cl)}\n")
    for c in cl: f.write(" ".join(map(str,c))+" 0\n")
# map for decoding
with open(sys.argv[6]+".map","w") as f:
    for (i,j,s),vs in X.items(): f.write(f"{i} {j} {s} {vs[0]}\n")
