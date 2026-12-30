"""Exact coefficient and orbit computations for two Walsh families. Python >= 3.9."""
from collections import Counter
from itertools import combinations, product
from math import comb

def family(m=4, switch=False):
    """Signed characters. An entry (s,e) represents s times the variable z_e."""
    assert m >= 4 and m & (m-1) == 0
    def w(a,b):
        return (-1)**(bin(a & b).count('1'))
    def entry(i,a,j,b):
        if i==j:
            return 1, (i,i)
        if i>j:
            return entry(j,b,i,a)
        if switch and i==0 and j in [1,2]:
            # Characters 1 and 2 agree on one half of block 0.
            k=1 if w(a,1)==w(a,2) else 2
            s=-1 if k==2 and j==2 else 1
            return s*w(a,1)*w(b,j),(0,k)
        return w(a,i^j)*w(b,i^j),(i,j)
    ind=list(product(range(m),repeat=2))
    return [[entry(i,a,j,b) for j,b in ind] for i,a in ind]

def validate(H,m):
    n=m*m
    assert H==list(map(list,zip(*H)))
    C={}
    for i,row in enumerate(H):
        for j,(s,e) in enumerate(row):
            C.setdefault(e, {})[i,j]=s
    assert len(C)==m+comb(m,2)
    S=Counter()
    D=Counter()
    for e,A in C.items():
        D[len({i for i,j in A})]+=1
        for f,B in C.items():
            T=Counter()
            for (i,k),a in A.items():
                for j in range(n):
                    if (k,j) in B: T[i,j]+=a*B[k,j]
            if e!=f:
                assert not any(T.values())
            else:
                S.update(T)
    assert S==Counter({(i,i):n for i in range(n)})
    print('row supports', sorted(D.items()))

def profile(H,reduce=None):
    n=len(H)
    V=list(product(range(n),repeat=2))
    P={u:u for u in V}
    def root(u):
        while P[u]!=u:
            P[u]=P[P[u]]
            u=P[u]
        return u
    edges=0
    for (a,c),(b,d) in combinations(V,2):
        sums=Counter()
        for (x,e),(y,f),(z,g),(t,h) in zip(H[a],H[b],H[c],H[d]):
            terms=Counter([e,h])
            terms.subtract([f,g])
            key=tuple(sorted((k,v) for k,v in terms.items() if v))
            if reduce is not None: key=reduce(key)
            sums[key]+=x*y*z*t
        if any(sums.values()):
            edges+=1
            P[root((a,c))]=root((b,d))
    sizes=sorted(Counter(root(v) for v in V).values())
    print('edges',edges,'components',len(sizes),'sizes',sizes)
    return sizes
if __name__=='__main__':
    for s in [False,True]:
        print('switched',s)
        H=family(switch=s)
        validate(H,4)
        for q in (None,1,2,3):
            print('torus' if not q else 'level '+str(q))
            result=profile(H,None if not q else lambda k: tuple((e,x%q) for e,x in k if x%q))

            assert len(result)==(16 if q==1 else 7 if not s else 6 if q==2 else 5)
