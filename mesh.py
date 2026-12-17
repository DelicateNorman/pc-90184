"""Finite cone tests independent of the rounding-work argument. CPython, exact."""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, lcm, isqrt

def sub(x,y):
    return (x[0]-y[0],x[1]-y[1])

def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]

def work(x,y,u,v):
    return dot(sub(x,y),sub(u,v))

def ray(rows,n):
    # Homogeneous system with one free variable, using integer row operations.
    M=list(map(list,rows))
    piv=[]
    for j in range(n):
        k=len(piv)
        r=next((a for a in range(k,n-1) if M[a][j]),None)
        if r is None: continue
        M[k],M[r]=M[r],M[k]
        for i in range(n-1):
            if i!=k and M[i][j]:
                z=[a*M[k][j]-b*M[i][j] for a,b in zip(M[i],M[k])]
                g=gcd(*z) or 1
                M[i]=[v//g for v in z]
        piv.append(j)
    if len(piv)!=n-1:return
    j,=set(range(n))-set(piv)
    z=[Q(1)]*n
    for i,k in enumerate(piv):z[k]=Q(-M[i][j],M[i][k])
    m=lcm(*(e.denominator for e in z))
    return tuple(int(m*e) for e in z)

def generators(P):
    # First two nodes are horizontal. Quotient by translation and rotation.
    assert P[0][1]==P[1][1]
    free=[i for i in range(2*len(P)) if i not in (0,1,3)]
    rows=[]
    for i,j in combinations(range(len(P)),2):
        d=sub(P[i],P[j])
        rows.append([d[k%2]*((k//2==i)-(k//2==j)) for k in free])
    rays=set()
    for active in combinations(rows,len(free)-1):
        a=ray(active,len(free))
        if not a:continue
        for sign in (-1,1):
            b=tuple(sign*x for x in a)
            if all(sum(x*y for x,y in zip(r,b))>=0 for r in rows):rays.add(b)
    assert rays
    for a in sorted(rays):
        z=[0]*(2*len(P))
        for k,b in zip(free,a):z[k]=b
        yield list(zip(z[::2],z[1::2]))

def test(P,k,skip_node=False):
    sides=[]
    c=10**6
    for i in range(k):
        j=(i+1)%k
        a,b=P[i],P[j]
        dx,dy=sub(b,a)
        h=isqrt(dx*dx+dy*dy)
        assert h*h==dx*dx+dy*dy
        n=(Q(dy,h),Q(-dx,h))
        c=min(c,*(dot(n,sub(a,x)) for x in P if dot(n,sub(a,x))>0))
        sides.append((i,j,n))
    N=bad=cnt=violations=0
    for U in generators(P):
        cnt+=1
        samples=[(p,u,u) for p,u in zip(P,U)]
        for i,j,n in sides:
            for t in (Q(1,7),Q(1,3),Q(1,2),Q(2,3),Q(6,7)):
                def mid(V):return tuple(x+t*(y-x) for x,y in zip(V[i],V[j]))
                d=t*(1-t)*work(P[i],P[j],U[i],U[j])
                v=tuple(a+d*b/c for a,b in zip(mid(U),n))
                samples.append((mid(P),mid(U),v))
        for (x,u,a),(y,v,b) in combinations(samples,2):
            violations+=work(x,y,a,b)<0
            bad+=work(x,y,u,v)<0
            N+=1
    assert bad
    assert (violations>0)==skip_node
    print('nodes',len(P),'extreme rays',cnt,'pairs tested',N,'uncorrected violations',bad,
          'invalid mesh' if skip_node else 'valid mesh','violations',violations)

if __name__=='__main__':
    test([(0,0),(4,0),(0,3),(1,1)],3)
    test([(0,0),(6,0),(6,6),(0,6),(1,3)],4)
    test([(0,0),(4,0),(4,4),(0,4),(2,2)],4)
    test([(0,0),(3,0),(6,0),(3,4),(0,4)],5)
    test([(0,0),(6,0),(3,4),(0,4),(3,0)],4,True) # skip a node on the bottom
