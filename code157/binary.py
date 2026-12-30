"""Exact tests for the binary chain: use the standard library with assertions."""
from itertools import permutations, product
from math import comb

def moment(n,b=4):
    if not n:return 1
    if b==1:return 2**(n-1)
    a=sum(comb(b*n,j)*2**j*(-1)**(n-1-j)*comb(b*n-2-j,n-1-j)
          for j in range(n))
    assert a%n==0
    return a//n

def low(b):
    D=T=Q=R=1
    for _ in range(b):
        D,T,Q,R=(D+1,T+3*D,Q+4*T+2*D*D+2*D-1,
                 R+5*Q+5*(T*D+T+D*D-D))
    return [1,1,D,T,Q,R]

def tuples(q,r):
    for tail in product(range(q),repeat=r-1):
        ev=(0,)+tail
        for od in set(permutations(ev)):
            p=[x for z in zip(ev,od) for x in z]
            yield tuple(x^y for x,y in zip(p,p[1:]+[0]))

def eliminate(q,r):
    S=set(tuples(q,r))
    n=len(S)
    while S:
        def initial(g):
            return next(i for i,x in enumerate(g) if not x&1)
        a=max(map(initial,S))
        best={g for g in S if initial(g)==a}
        def isolated(g,t):
            for j in range(a%2,len(g),2):
                if j==a:continue
                h=list(g)
                h[a]^=t
                h[j]^=t
                if tuple(h) in S:return False
            return True
        assert all(isolated(g,t) for g in best for t in range(1,q,2))
        S.difference_update(g for g in best if g[a])
        assert all(isolated(g,t) for g in best if not g[a] for t in range(2,q,2))
        S.difference_update(best)
    return n

for b in range(1,7):
    assert [moment(i,b) for i in range(6)]==low(b)
print("depth 4:",[moment(i) for i in range(13)])
assert [moment(i) for i in range(6,9)]==[11843,92842,744277]
for q in (2,4,8):
    print("inner group",q,"balanced tuples excluded, 2 to 8 runs:",
          [eliminate(q,r) for r in (1,2,3,4)])
