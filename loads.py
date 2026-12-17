"""Local stress, tie and cut diagnostics using rational arithmetic."""
from fractions import Fraction as Q
from itertools import combinations, product

def minus(a,b):return tuple(x-y for x,y in zip(a,b))
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def dot(a,b):return a[0]*b[0]+a[1]*b[1]

def cost_load(P,J):
    v=[[Q(0),Q(0)] for x in P]
    w=0
    for (i,j),p in J.items():
        d=minus(P[i],P[j])
        for k,t in enumerate(d):
            v[i][k]+=p*t
            v[j][k]-=p*t
        w+=p*dot(d,d)**2
    return w,v

def uncross(P,b):
    J={(0,1):Q(2)}
    if len(P)==4:J[2,3]=Q(3)
    B={(i,j):b[i]*b[j] for i,j in combinations(range(len(P)),2)}
    eps=min(J[ij]/w for ij,w in B.items() if w>0)
    new={ij:J.get(ij,0)-eps*w for ij,w in B.items()}
    assert min(new.values())==0
    u,p=cost_load(P,J)
    v,q=cost_load(P,new)
    assert p==q and v<u
    S=[[sum(a*x[i]*x[j] for a,x in zip(b,P)) for i in range(2)] for j in range(2)]
    assert u-v==eps*((S[0][0]+S[1][1])**2+2*sum(dot(row,row) for row in S))
    wrong=new.copy()
    wrong[0,2]+=Q(1,100003)
    assert cost_load(P,wrong)[1]!=p

def stresses():
    count=0
    for a,b,c,d in product(range(1,6),repeat=4):
        P=[(7-a,4-a),(7+b,4+b),(7+c,4-2*c),(7-d,4+2*d)]
        z=[Q(b,a+b),Q(a,a+b),-Q(d,c+d),-Q(c,c+d)]
        uncross(P,z)
        count+=1
    for a,b in product(range(1,7),repeat=2):
        uncross([(2-a,4+2*a),(2+b,4-2*b),(2,4)],[Q(b,b+a),Q(a,b+a),Q(-1)])
        count+=1
    print('uncross / shorten',count,'preserved, cost reduced; wrong loads rejected',count)

def incidence(x,y,e,r):
    # Per unit conductance; compute by solving the two scalar equations.
    f=(x[0],r*x[1])
    z=minus(x,y)
    m=Q(det(z,e),det(f,e))
    R=Q(-det(f,z),det(f,e))
    assert m>0
    assert all(m*f[k]==z[k]+R*e[k] for k in range(2))
    return m,R

def cuts():
    count=wrong=0
    for r,i,j,axis,sgn in product((Q(3,2),Q(4),Q(11)),range(0,8),range(0,8),range(2),(-1,1)):
        s,t=sgn*Q(i,128),sgn*Q(j,128)
        def swap(x):return x[::-1] if axis else x
        x,y=swap((2+s,s)),swap((-3-t,t))
        a,b=incidence(x,y,swap((1,1)),r)
        c,d=incidence(y,x,swap((-1,1)),r)
        T=(a*s+c*t)*(1 if axis else r)
        assert b+d==T and sgn*T>=0 and ((b==d==0)==(i==j==0))
        wrong+=b-d!=T
        count+=1
    print('axial cuts',count,'wrong orientations distinguished',wrong)
    assert wrong>0
    n=0
    for i,j in product(range(1,25),repeat=2):
        # at vertex (2,1), r=2, F is tangent to one incident side.
        a,b=(-1,-1),(0,1)
        x=(2-Q(1,2**i),1-Q(1,2**i))
        y=(2,1+Q(1,2**j))
        m,R=incidence(x,y,a,2)
        incidence(y,x,b,2)
        assert det(a,minus((0,0),(2,1)))*det(a,b)>0
        assert det(a,minus((0,0),(2,1)))*det(a,(0,-1))<0
        assert R<0
        n+=1
    print('corner scale pairs',n)

def ties():
    n=0
    x=(0,-1)
    for r in (2,3,7):
        for L in combinations(range(-4,5),4):
            values=[incidence(x,(i,1),(1,0),r) for i in L]
            avg=sum(R for m,R in values)/sum(m for m,R in values)
            assert all(sum(R-avg*m for m,R in values[:j])<0 for j in (1,2,3))
            assert values[-1][1]-avg*values[-1][0]>0
            n+=1
    print('ordered atom splits',n,'reversals fail',n)

if __name__=='__main__':
    stresses()
    cuts()
    ties()
