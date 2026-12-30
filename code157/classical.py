"""Enumerate color automorphisms for small ordered abelian flags."""
from itertools import permutations, product
from math import prod

if not __debug__:
    raise SystemExit("Run with assertions enabled")

def verify(r):
    points=list(product(*(range(q) for q in r)))
    n=len(points)
    def color(x,y):
        for i in reversed(range(len(r))):
            if x[i]!=y[i]:
                return i,(x[i]-y[i])%r[i]
        return -1,0
    table=[[color(x,y) for y in points] for x in points]
    # Count the stabilizer of 0, then multiply by orbit length.
    stabilizer=[]
    for tail in permutations(range(1,n)):
        perm=(0,)+tail
        if all(table[x][y]==table[perm[x]][perm[y]]
               for x in range(n) for y in range(n)):
            stabilizer.append(perm)
    size=n*len(stabilizer)
    assert size==prod(q**prod(r[i+1:]) for i,q in enumerate(r))
    # The stabilizer and the coordinate translations generate the group.
    lookup={x:i for i,x in enumerate(points)}
    translations=[tuple(lookup[tuple((u+v)%q for u,v,q in zip(x,h,r))]
                        for x in points) for h in points]
    # A central element commutes with regular translations so is a translation.
    center=[p for p in translations if all(
        all(p[s[i]]==s[p[i]] for i in range(n)) for s in stabilizer)]
    assert len(center)==r[0]
    print("indices",r,"order",size,"center",len(center))

for r in [(2,2),(2,3),(3,2),(2,4),(4,2),(2,2,2),(3,3)]:
    verify(r)

for m in [4,8,16,32]:
    print("Walsh side",m,"ordinary",m**(m+1),
          "switched",(m//2)**(2*m+1)*2**(3*m//2))
