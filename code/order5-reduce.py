# order5-reduce: one seed per orbit of the replacements: tau -> tau^k (k in Z_T^*) and multipliers lambda in Z_g^*.
# Proposition 4.3, step 2: a seed is kept iff its (block-canonical) row-block-0 key is the lex-min over all images (k, lambda) that satisfy
# the leaf normalisation (a0[1]=0, a_j[0]=0, and a0[2] in {0,1} when g is prime).
import sys, math
n,B,T=map(int,sys.argv[1:4]); g=n-1; inp=sys.argv[4]; outp=sys.argv[5]
prime=all(g%d for d in range(2,int(g**.5)+1))
units=[l for l in range(1,g) if math.gcd(l,g)==1]
def rots(a): return [tuple((a[(s+r)%T]-a[r])%g for s in range(T)) for r in range(T)]
def key_of(a0,bl): return (tuple(a0), tuple(sorted(min(rots(a)) for a in bl)))
def images(a0,bl):
    # a0: tuple over s=1..T-1 (index s-1); bl: list of T-tuples
    A0=[None]+list(a0)
    for k in range(1,T):
        if math.gcd(k,T)!=1: continue
        f0=[None]+[A0[(k*s)%T] for s in range(1,T)]
        c=f0[1]; f0=[None]+[(x-c)%g for x in f0[1:]]
        fb=[tuple((a[(k*s)%T]-a[0])%g for s in range(T)) for a in bl]
        for l in units:
            g0=[(l*x)%g for x in f0[1:]]
            if prime and T>=3 and g0[1]>1: continue
            gb=[tuple((l*x)%g for x in a) for a in fb]
            yield key_of(g0,gb)
kept=0; tot=0
with open(outp,"w") as fo:
    for line in open(inp):
        v=list(map(int,line.split()))
        if not v: continue
        tot+=1
        a0=tuple(v[:T-1]); bl=[tuple(v[T-1+j*T:T-1+(j+1)*T]) for j in range(B-1)]
        me=key_of(a0,bl)
        assert me==(a0,tuple(bl)), "leaf not block-canonical"
        if all(me<=im for im in images(a0,bl)):
            kept+=1; fo.write(line)
print(f"n={n}: leaves {tot} kept {kept}")
