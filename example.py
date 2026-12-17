"""A diffuse four-side example with two massive interior sites. Exact checks."""
from fractions import Fraction as Q
from collections import defaultdict

a,c=Q(1,2),Q(1,4)
sign=(-1,1)

def model(Z):
    P=defaultdict(Q)
    J=defaultdict(Q)
    def link(x,y,w):
        assert x!=y
        J[tuple(sorted([x,y]))]+=w
    def chain(r,k):
        prefix=0
        L=sorted(r,key=lambda x:x[k])
        for i,x in enumerate(L):
            prefix+=r[x]
            assert prefix<=0
            if i+1<len(L):
                y=L[i+1]
                link(x,y,-prefix/(y[k]-x[k]))
        assert prefix==0
    for e in sign:
        h=(e*a,0)
        P[h]=2
        vert={}
        hor={}
        for t,w in Z:
            x=(e,t)
            P[x]+=w
            link(h,x,2*w)
            vert[x]=2*w*t
            y=(c*t,e)
            P[y]+=w
            hor[y]=w*c*t
            if e==1:link(y,(c*t,-1),2*w)
        for s in sign:
            x=(s*c,e)
            P[x]+=1
            link(x,(s*a,0),4)
            hor[x]=Q(5*s,4)
        chain(vert,1)
        chain(hor,0)
    return dict(P),dict(J)

def target(i,j):
    # Analytic integrals for the unnormalized law.
    def U(k):return Q(1,k+1) if k%2==0 else Q(0)
    return sum(e**i*U(j)+(c**i)*U(i)*e**j+
               2*(e*a)**i*0**j+sum((s*c)**i*e**j for s in sign) for e in sign)

def check(P,J):
    if not (sum(P.values())==12 and min(P.values())>0 and min(J.values())>=0): return False
    for i in range(6):
        for j in range(6-i):
            if sum(p*x**i*y**j for (x,y),p in P.items())!=target(i,j):return False
    for x in P:
        for k,r in enumerate([1,4]):
            total=sum(w*(x[k]-(b if x==d else d)[k]) for (d,b),w in J.items() if x in (d,b))
            if total!=r*P[x]*x[k]:return False
    return all(x in P and y in P and x!=y for x,y in J)

def run(W):
    Z=sorted((e*t,w/2) for e in sign for t,w in W)
    P,J=model(Z)
    assert check(P,J)
    for edge in J:
        assert not check(P,{**J,edge:J[edge]+Q(1,997)})
    for x in P:
        assert not check({**P,x:P[x]+Q(1,991)},J)
    print(len(P),'sites',len(J),'edges, moments through degree 5; rejected',
          len(P)+len(J),'mutations; (A,B) =',target(2,0)/12,target(0,2)/12)
    return set(P)

if __name__=='__main__':
    X=run([(Q(1,10),Q(295,1152)),(Q(1,2),Q(1957,4032)),(Q(9,10),Q(695,2688))])
    Y=run([(Q(1,5),Q(95,189)),(Q(1,2),Q(32,2457)),(Q(4,5),Q(170,351))])
    assert X!=Y
    for n in [1,2,7,16,41]:
        P,J=model([(Q(2*i+1-n,n),Q(1,n)) for i in range(n)])
        # Independent backwards generator: avoid the moment condition on midpoint sums.
        for x in P:
            rate={y:J.get(tuple(sorted([x,y])),Q(0))/P[x] for y in P if y!=x}
            assert all(isinstance(w,Q) for w in rate.values())
            for k,r in enumerate([1,4]):
                assert sum(w*(y[k]-x[k]) for y,w in rate.items())==-r*x[k]
    print('5 midpoint meshes independently checked')
