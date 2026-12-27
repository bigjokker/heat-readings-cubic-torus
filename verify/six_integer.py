"""Self-contained order-six compact certificate.
Python 3.11 and python-flint. No table inputs or modular reconstruction.
Cleared theta numerators, Newton interpolation, exact Bernstein subdivision.
Adapted from earlier integer and transition checks and from the checker for orders 1-5.
"""
import flint
from flint import fmpz_poly as Poly
from math import comb, factorial as fac, prod, isqrt
from fractions import Fraction as F
from itertools import permutations
from time import perf_counter
flint.ctx.threads=1
start=perf_counter()
r,N,h,l,n=6,2100,21,253,2079
Q=F(18,25)
S=1<<360
def log(*x):print(round(perf_counter()-start,2),*x,flush=True)
def check(ok,msg):
    if not ok:raise ArithmeticError(msg)
eps=11896212411536401235
def analytic_tail():
    # Use exact sums through 2048. Products of nonnegative Laurent norms.
    check(F(9,10)*F(2050,2049)**17<F(91,100) and
          F(200,9)*2049**17*F(9,10)**2049<1,"tail decrease")
    check(1+2*sum(F(9,10)**(i*i) for i in range(1,21))+20*F(9,10)**441<6,"B cap")
    e=2048;den=10**e
    m=[[0]*r for _ in range(r)]
    for j in range(1,e+1):
        t=[sum(2**(i+1)*fac(i)*comb(j//v+i,2*i+1) for v in range(1,j+1,2) if j%v==0)
           for i in range(r)]
        v=9**j*10**(e-j)
        for u in range(r):
            for i in range(r):m[i][u]+=t[i]*v
            v*=j
    M=6**36*sum(prod(m[i][p[i]]//den+2 for i in range(r)) for p in permutations(range(r)))
    check(F(M*S)*F(4,5)**(N+1)<eps*Q**h,"sup norm")
    check(F(4,5)*F(2102,2101)**3<1,"derivatives")
    log("analytic tail and derivatives justified")

def mul(f,g):return f.mul_low(g,N+1)
def dt(f):return -f.derivative().left_shift(1)
def cleared(z):
    # Direct derivatives from ordinary Chebyshev polynomials.
    theta=[Poly([1])]+[Poly() for _ in range(r)]
    for k in range(1,isqrt(N)+1):
        p=2*Poly.chebyshev_t(k)
        for a in range(r+1):
            theta[a][k*k]=p(z)
            p=p.derivative()
    B=theta[0];db=dt(B);p=Poly([1])
    for a in range(1,r+1):
        theta[a]=mul(theta[a],p)
        if a<r:p=mul(p,B)
    P=[None]
    tab={0:Poly([1])}
    for a in range(1,r+1):
        f=theta[a]
        for k in range(1,a):
            f=f-mul(P[k],theta[a-k])*comb(a-1,k-1)
        P.append(f)
        row=[f]
        for j in range(1,r):
            f=mul(dt(f),B)-mul(f,db)*(j+a-1)
            row.append(f)
        nxt={}
        for mask,y in tab.items():
            for j,x in enumerate(row):
                if mask>>j&1:continue
                key=mask|(1<<j)
                val=mul(x,y)
                nxt[key]=nxt.get(key,Poly())+(-val if (mask>>j).bit_count()%2 else val)
        tab=nxt
    d=tab[63]
    check(d.truncate(h).is_zero(),"low q powers")
    check(d[h]==prod(2**(i+1)*fac(i)**2 for i in range(r)),"leading term")
    return d.right_shift(h)


def build():
    q=Poly([0,1])
    v=[None]*(l+1)
    a=l//2
    for i in range(l-a+1):
        p=cleared(i)
        v[a+i]=p
        if i and i<=a:v[a-i]=Poly([(-1 if j%2 else 1)*p[j] for j in range(n+1)])
        if i%8==0 or i==l-a:log("theta at integer z",i)
    ends=(v[a-1],v[a+1])
    for i in range(1,l+1):
        for j in range(l,i-1,-1):
            u=v[j]-v[j-1]
            v[j]=u//i
            check(i*v[j]==u,"exact Newton division")
    # Horner homogenization. Convert the z variable to (x-1)/(x+1).
    top=[v.pop()]
    for i in range(l-1,-1,-1):
        c=i-a
        g=v.pop()
        top=[x*(-1-c)+y*(1-c)+g*comb(l-i,j)
             for j,(x,y) in enumerate(zip(top+[Poly()],[Poly()]+top))]
    check((top[0],top[-1])==ends,"angular endpoints")
    log("angular homogenization complete")
    table=[]
    powQ=[18**i*25**(n-i) for i in range(n+1)]
    bt=[comb(n,i) for i in range(n+1)]
    for j,p in enumerate(top):
        scale=comb(l,j)*powQ[0]
        g=Poly([p[i]*powQ[i] for i in range(n,-1,-1)])
        val=g(q+1)
        check(val[n]==p[0]*powQ[0] and val[0]==g(1),"time endpoints")
        table.append([(int(val[n-i])*S)//(scale*t) for i,t in enumerate(bt)])
        if j%32==0:log("Bernstein floors through",j)
    check(len(table)==l+1 and sum(map(len,table))==528320,"shape")
    return table
def error(t=0,w=0):
    if t+w>3 or min(t,w)<0:raise ValueError("order")
    # Time derivative in q, angular derivative in z. First term bounds the
    # entire analytic tail by decreasing (m^d (Q/rho)^m), second term bounds
    # derivatives of the one-unit Bernstein floor errors.
    e=eps*(F(2101)/Q)**t*(36*2101)**w + (2*n/Q)**t*l**w
    return e.numerator//e.denominator+1

# Indices are k angular then j time. Values in units 2^-360.
A=10**12
ql=F(233602887058,A); qr=F(397267253705,A); gap=F(1,A)
z0=-F(75680421513,A)
T=2**800
def weights(m,x):
    # Scale 2^800, each weight rounded down. Use a single exact recurrence.
    x=F(x)
    if x==1:return [0]*m+[T]
    a=x.numerator;d=x.denominator;b=d-a
    check(0<=a<d,"binomial argument")
    v=b**m
    den=d**m
    w=[]
    for j in range(m+1):
        w.append((v*T)//den)
        if j<m:v=v*a*(m-j)//(b*(j+1))
    check(v==a**m,"weight recurrence")
    return w
def dot(c,w):return sum(x*y for x,y in zip(c,w))
def lower(c,w):
    # Lower bound for scaled binomial mean of the list. All rounding absolute.
    return (dot(c,w)-sum(map(abs,c)))//T

def outer(c,w,left):
    # Positivity on a closed outer interval by a secant in the coefficient
    # index. First test at its finite boundary and then a first moment.
    if min(c)>0:return 1
    if not left:c=c[::-1];w=w[::-1]
    if c[0]<=0 or lower(c,w)<=0:return -1
    i=next(i for i,v in enumerate(c) if v<=0)
    j=len(c)-1-next(i for i,v in enumerate(c[::-1]) if v<=0)
    if max(c[i:j+1])>0:return -2
    if i==j:return -4
    if lower([(j-k)*v for k,v in enumerate(c)],w)<0:return -3
    return 3

def restrict_z(data,x,left):
    # Resample all angular coefficients on [-1,z0] or [z0,1],
    # with x=(z0+1)/2. Common absolute error <2 in scaled units.
    if not left:data=data[::-1];x=1-x
    check(max(max(map(abs,row)) for row in data)*(l+1)<T,"contraction error")
    a=flint.fmpz_mat(data)
    for k in range(0,l+1,32):
        h=min(32,l-k+1)
        w=flint.fmpz_mat([weights(i,x)+[0]*(l-i) for i in range(k,k+h)])
        c=w*a
        for s in range(h):
            yield [int(c[s,j])//T for j in range(n+1)]
def tails(table,edge,left,extra=0):
    w=weights(n,edge/Q)
    e=error()+extra
    failed=[];hist={}
    for k,c in enumerate(table):
        t=outer([b-e for b in c],w,left)
        hist[t]=hist.get(t,0)+1
        if t<0:failed.append(k)
    log("outer",edge,"low" if left else "high",hist,"issues",failed[:4],failed[-4:])
    return len(failed)==0 and sum(hist.values())==l+1

def negative(b):
    check(min(b[0])>error(),"other sign at z=-1")
    grid=[ql+gap,F(29,100),F(35,100),F(38,100),qr]
    for i,z in enumerate([1,F(2,5),F(1,10),z0]):
        t=weights(l,F(1+z)/2)
        # A lower coefficientwise bound for -F on this ray.
        c=[lower([-v for v in col],t)-error() for col in zip(*b)]
        signs=[(1 if v>0 else -1) for v in c if v]
        sw=sum(x!=y for x,y in zip(signs,signs[1:]))
        vals=[lower(c,weights(n,x/Q)) for x in grid[i:i+2]]
        log("negative witness",z,"sign changes",sw,"margins",*[str(v)[:12] for v in vals])
        check(c[0]<0 and c[-1]<0 and sw==2 and min(vals)>0,"negative ray")
    for z in (F(-1),F(1,4),F(1)):
        s=-1 if z==F(1,4) else 1
        t=weights(l,(z+1)/2)
        v=lower([lower([s*a for a in col],t) for col in zip(*b)],weights(n,F(1,3)/Q))
        check(v>error(),"log 3 witness")
    log("log(3) signs +,-,+ and z=-1 always positive")

def sub_positive(c,a,b):
    # Test positivity over [a,b] using two exact angular subdivisions.
    def subs(row,x,left):
        if not left:return subs(row[::-1],1-x,True)[::-1]
        p=x.numerator;d=x.denominator
        if p==d:return row
        out=[]
        for i in range(len(row)):
            out.append(row[0]*d**(len(row)-1))
            row=[v*(d-p)+w*p for v,w in zip(row,row[1:])]
        return out
    a=F(a);b=F(b)
    check(-1<=a<=b<=1,"z interval")
    if a==b==-1:return c[0]>0
    # [-1,b] then [a,b]
    v=subs(subs(c,(1+b)/2,True),(1+a)/(1+b),False)
    return min(v)>0

def band(b,a,r,s,sg):
    # Angular Bernstein coefficients bounding sg*dq^r dz^s F below
    # throughout a time band of width 10^-12. Normative error is absolute.
    k0=n-r;w=weights(k0,a/Q)
    h=F(2*n)*gap/min(a,Q-a)
    check(h<=1,"tilt")
    mat=b
    if s==1:mat=[[v-u for u,v in zip(c,d)] for c,d in zip(b,b[1:])]
    if s==2:mat=[[v-2*u+t for t,u,v in zip(c,d,e)] for c,d,e in zip(b,b[1:],b[2:])]
    scale=F(1)
    if r:
        check(r==1,"q derivative")
        scale*=n/Q
    if s:
        scale*=F(l,2)
        if s==2:scale*=F(l-1,2)
    E=error(r,s)
    vals=[]
    for c in mat:
        if r:c=[v-u for u,v in zip(c,c[1:])]
        lo=lower([sg*v for v in c],w)
        absupper=-lower([-abs(v) for v in c],w)
        val=scale*(lo-h*absupper)-E
        vals.append(val.numerator//val.denominator)
    return vals

def local(b):
    # Left touch at +1. Strict angular and time decrease there.
    la=F(99,100)
    check(sub_positive(band(b,ql,0,0,1),-1,la),"left outside")
    check(sub_positive(band(b,ql,0,1,-1),la,1),"left angular")
    check(band(b,ql,1,0,-1)[-1]>0,"left slope")
    log("left contact certified",ql,ql+gap)
    # Right touch away from either angular endpoint. Strict convexity,
    # strictly increasing in q, and no zeros on complementary strips.
    za=F(-8,100);zb=F(-7,100)
    lower0=band(b,qr,0,0,1)
    check(sub_positive(lower0,-1,za),"right exterior A")
    check(sub_positive(lower0,zb,1),"right exterior B")
    check(sub_positive(band(b,qr,0,2,1),za,zb),"right convexity")
    check(sub_positive(band(b,qr,1,0,1),za,zb),"right slope")
    log("right contact certified",qr,qr+gap)

def main():
    analytic_tail()
    b=build()
    negative(b)
    local(b)
    ok=tails(b,ql,True)
    for side in (True,False):
        ok=tails(restrict_z(b,(1+z0)/2,side),qr+gap,False,2) and ok
    check(ok,"outer ranges")
    log("PASS exact two contacts and signs in the full compact interval")
if __name__=="__main__":main()
