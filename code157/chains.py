"""Two-step chains. Inner characters modulo u, outer positions modulo v."""
from itertools import product

def excess(u,v,k):
    count=0
    tails=list(product(range(u),repeat=k-1))
    for w in product(range(v),repeat=k-1):
        labels=(0,)+w
        for t in tails:
            p=(0,)+t+(0,)
            counts=[0]*(u*v)
            for j,a in enumerate(labels):
                counts[a*u+p[j]]+=1
                counts[a*u+p[j+1]]-=1
            if any(counts):continue
            stack=[]
            for j,a in enumerate(labels):
                g=(p[j]-p[j+1])%u
                if stack and stack[-1][0]==a:
                    g=(g+stack.pop()[1])%u
                if g:stack.append((a,g))
            count+=bool(stack)
    return count

for u,v in [(2,2),(2,3),(3,2),(3,3),(4,2),(2,4),(4,3),(3,4)]:
    gaps=[excess(u,v,k) for k in range(1,7)]
    assert gaps==[0]*5+[(u-1)*(v-1)*(u+v-4)]
    print("inner",u,"outer",v,"gaps",gaps)
