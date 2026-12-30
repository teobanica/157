"""Exact third moment bounds at side four by specialization of Laurent equations."""
from profiles import family
from itertools import product
from collections import Counter

mod=1009
n=16
def colour(k,sw):
    d,e=divmod(k,4)
    if not sw:return (d,0 if d else e)
    if d:return (min(d,3^d) if d!=3 else d,0)
    return (0,1 if e in (1,2) else e)

def gram(sw):
    H=family(4,sw)
    # Specialize independent monomials to nonzero field elements
    values={(i,j):pow(11,2**(4*i+j)+4*i+j,mod) for i in range(4) for j in range(i,4)}
    h=[[s*values[e]%mod for s,e in row] for row in H]
    inv=[[pow(x,-1,mod) for x in row] for row in h]
    vectors=[[x*y%mod for x,y in zip(h[i],inv[j])] for i,j in product(range(n),repeat=2)]
    return [[sum(x*y for x,y in zip(vectors[16*j+i],v))%mod for v in vectors]
            for i,j in product(range(n),repeat=2)]

def run(sw):
    G=gram(sw)
    triples=Counter(tuple(colour(t,sw) for t in (u,v,u^v)) for u,v in product(range(n),repeat=2))
    pivots={}
    for a,b,c,x,z in product(range(n),repeat=5):
        L=a*n+x
        R=c*n+z
        row={n*(x^y)+(x^z):G[L][b*n+y]*G[b*n+y][R]%mod for y in range(n)}
        col=n*(a^b)+(a^c)
        row[col]=(row.get(col,0)-n*G[L][R])%mod
        row={j:v for j,v in row.items() if v}
        while row:
            i=min(row)
            if i not in pivots:
                s=pow(row[i],-1,mod)
                pivots[i]={j:v*s%mod for j,v in row.items()}
                break
            r=row[i]
            for j,v in pivots[i].items():
                t=(row.get(j,0)-r*v)%mod
                if t:row[j]=t
                else:row.pop(j,None)
        if len(pivots)==n*n-len(triples):break
    print('switched',sw,'triangle types',len(triples),'rank',len(pivots),'upper',n*n-len(pivots),'last',a,b,c,x,z,flush=True)
if __name__=='__main__':
    run(True)
    run(False)
