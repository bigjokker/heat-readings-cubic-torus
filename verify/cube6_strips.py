"""Taylor and Bernstein proof at the two ends of the early region.
The only floating point values below are elapsed times and diagnostic ratios.
"""
from fractions import Fraction as F
from math import comb,factorial as fac,prod
from time import perf_counter
from functools import lru_cache
A=30
L=200
D=1<<320
U=12
Y=8
start=perf_counter()
def require(ok,msg):
    if not ok: raise ArithmeticError(msg)
def log(*x):print(round(perf_counter()-start,2),*x,flush=True)

def ceildiv(x,y):return -(-x//y)
def trunc(x,y):return (1 if x>=0 else -1)*(abs(x)//y)
def falling(n,j):return comb(n,j)*fac(j)
def add(a,b,sign=1):
    if len(a)<len(b):
        a.extend([0]*(len(b)-len(a)))
    for j,v in enumerate(b):a[j]+=v*sign
    return a
import flint
flint.ctx.threads=1
def prodpoly(a,b):
    return [int(x) for x in (flint.fmpz_poly(a)*flint.fmpz_poly(b)).coeffs()]
def check_tails():
    require(A==30 and Y==8 and U==12 and L>=200,"fixed parameters")
    require(fac(10)*8**10<=2**52 and 12*F(8,7)/2<7,"exponential cap")
    b0=2**62*22**6*F(3,8)**(16*16-42)
    b1=2**62*6**6*F(3**84,2**(2*L+2))
    require(F(7,6)**6*F(3,8)**6<F(1,2),"tail ratios")
    require(2*(b0+b1)<F(1,2**135),"tail sizes")
    require(F(46,125)*sum(F(1,fac(j)) for j in range(9))>1,"exp(-1)")
    log("omitted per-entry terms below 2^-135")

# Cases use v=u^2/4 or y^2 and x=v/b in [0,1].
# Each column has degree <=1 in eta=A/a. Keep integer coefficients at its
# two endpoints in the Bernstein basis for eta.
def u_leading(r):
    b=F(U**2,4)
    def times_c(p,parity=1,step=None):
        return [sum(comb(2*n+parity,2*k+parity)*p[k]*
              (1 if step is None else 2*k+1-2*(step+1)*(n-k))
                   for k in range(n+1)) for n in range(L+1)]
    co=[1]*(L+1)
    for j in range(r-1):co=times_c(co,0)
    p=[1]*(L+1)
    cols=[]
    for j in range(r):
        vals=p
        for k in range(r-j-1):vals=times_c(vals)
        terms=[]
        for c in range(2 if j==0 else 1):
            scaled=[]
            for n in range(L+1):
                t=(A*vals[n]-2*c*(2*n+1)*co[n])*b.numerator**n
                scaled.append(trunc(t*D,A*fac(2*n+1)*b.denominator**n))
            terms.append(scaled)
        cols.append(terms)
        if j+1<r:p=times_c(p,step=j)
    return cols

def y_leading(r):
    cols=[[[D]+[0]*L]]
    for j in range(1,r):
        terms=[]
        for c in (0,1):
            terms.append([trunc(D*Y**(2*n)*(A*falling(2*n+1,j-1)-c*falling(2*n+1,j)),
                                A*fac(2*n+1)) for n in range(L+1)])
        cols.append(terms)
    return cols

def remainder(r,side,j):
    # Each integer is an upper bound on |coefficient| in units of 1/D.
    out=[8]*(L+1)  # 1 leading + 7 correction roundings
    for n in range(L+1):
        s=2*n+1
        for m in range(4 if side=='u' else 2,16):
            if side=="u":
                if m%2: continue
                count=comb(m//2+r-1,r-1)
                num=count*fac(j)*(s+m*A)**j*(m+1)*(r+m)**s*A
                if j==0:num+=count*2*s*(r+m)**(s-1)
                num*=U**(2*n)
                den=A*fac(s)*2**(2*n)
            else:
                if j==0:
                    num=4*A*m**(s+1)
                    den=fac(s)
                else:
                    num=(m+1)**(s+1)*(s+m*A)**(j-1)*(A+s+m*A)
                    den=A*fac(s)
                num*=Y**(2*n)
            out[n]+=ceildiv(num*D*46**(m*A),den*125**(m*A))
    return out


def u_egf(r):
    # Leading W_j * C_0^(r-j-1). EGF multiplied by S!. Also C_0^r.
    def mult(x,par=1,der=None):
        return [sum(comb(2*n+par,2*k+par)*x[k]*
              (1 if der is None else 2*k+1-2*(der+1)*(n-k))
                   for k in range(n+1)) for n in range(L+1)]
    co=[1]*(L+1)
    for j in range(r-1):co=mult(co,0)
    p=[1]*(L+1)
    cols=[]
    for j in range(r):
        vals=p
        for k in range(r-j-1):vals=mult(vals)
        cols.append(vals)
        if j+1<r:p=mult(p,der=j)
    return cols,co

def corrections(r,side):
    # Rounded coefficients of c^(5-b), b=-1,...,5. The entire correction
    # has one common factor xi = exp(-ma)/( (46/125)^(mA) * c^5 ) in [0,1].
    m=2 if side=="u" else 1
    if side=="u":p,co=u_egf(r)
    U2=(U//2)**2
    require(U%2==0,"even width")
    pp=[[[] for b in range(7)] for j in range(r)]
    for n in range(L+1):
        s=2*n+1
        if side=="u":
            # Multiply by H=2cosh(2w)-1 and C_0^r, w=sqrt(v).
            h=[r*comb(s,2*k+1)*(2*4**(n-k)-(n==k)) for k in range(n+1)]
            extra=-2*sum(h[k]*(2*k+1)*co[k] for k in range(n+1))
            cols=[[0]*7 for j in range(r)]
            for j in range(r):cols[j][1]=sum(h[k]*p[j][k] for k in range(n+1))
            cols[0][0]=extra
            for k in range(n+1):
                t=2*k+1
                pol=[4*2**t*comb(s,t)*co[n-k]]
                for j in range(r):
                    for b,v in enumerate(pol):cols[j][b+1]+=v
                    pol=[(b+t)*v-(2*pol[b-1] if b else 0) for b,v in enumerate(pol+[0])]
        else:
            cols=[[0]*7 for j in range(r)]
            cols[0][2]=-4
            for j in range(1,r):
                # 2^S (p_j(S,a)/a - p_{j-1}(S,a))
                for k in range(j+1):
                    cols[j][j-k]+=2**s*comb(j,k)*falling(s,k)*(-1)**(j-k)
                for k in range(j):
                    cols[j][j-k]-=2**s*comb(j-1,k)*falling(s,k)*(-1)**(j-1-k)
        num=D*(U2 if side=="u" else Y**2)**n*46**(m*A)
        den=fac(s)*A*125**(m*A)
        for j,row in enumerate(cols):
            for b,v in enumerate(row):pp[j][6-b].append(trunc(num*v*A**b,den))
    return pp
Poly=flint.fmpz_poly

def jet(c,i):
    return Poly([comb(k,i)*c[k] for k in range(i,len(c))])

def signed_linear(base,first,r):
    # Determinant over x,c and xi with xi^2 set to zero.
    tab={(0,0,0):Poly([1])}
    for j in range(r):
        nxt={}
        B=base[j][:1]+[[a-b for a,b in zip(base[j][1],base[j][0])]] if len(base[j])>1 else base[j]
        ops=[[(e,0,jet(c,i)) for e,c in enumerate(B)]+
             [(e,1,jet(c,i)) for e,c in enumerate(first[j]) if any(c)] for i in range(r)]
        for (mask,a,b),p in tab.items():
            for i in range(r):
                if mask>>i&1:continue
                t=-p if (mask>>i).bit_count()%2 else p
                for e,k,d in ops[i]:
                    if b+k>1:continue
                    key=mask|(1<<i),a+e,b+k
                    nxt[key]=nxt.get(key,Poly())+t*d
        tab=nxt
    def get(k):
        return [tab.get(((1<<r)-1,a,k),Poly()) for a in range(1+max(e for _,e,b in tab if b==k))]
    return get(0),get(1)

def unsigned_remainder(base,first,r,side):
    # per(A+P+R) - per(A) - linear coefficient of per(A+xi P).
    tab={(0,0):Poly([1])}
    for j in range(r):
        a=[max(map(abs,z)) for z in zip(*base[j])]
        b=[sum(map(abs,z)) for z in zip(*first[j])]
        c=remainder(r,side,j)
        ops=[(jet(a,i),jet(b,i),jet(c,i)+D//2**135) for i in range(r)]
        nxt={}
        for (mask,degree),p in tab.items():
            for i in range(r):
                if mask>>i&1:continue
                for e,d in enumerate(ops[i]):
                    key=mask|(1<<i),min(degree+e,2)
                    nxt[key]=nxt.get(key,Poly())+p*d
        tab=nxt
    return tab[((1<<r)-1,2)]

def positive(co,detail):
    m=co.degree()
    if min(co.coeffs())>=0 and co[0]>0:
        log(detail,"positive power",m)
        return True
    # [x^i] z(x) -> (1+w)^m z(w/(1+w)) by reversal and translation.
    p=Poly(list(reversed(co.coeffs())))(Poly([1,1]))
    fail=[i for i in range(m+1) if p[m-i]<=0]
    log(detail,"Bernstein",m,"nonpositive",len(fail),"first",fail[:3],"right sign",p[0]>0)
    return not fail

def proof(side):
    r=6
    log("start",side)
    base=u_leading(r) if side=="u" else y_leading(r)
    first=corrections(r,side)
    hi=unsigned_remainder(base,first,r,side)
    require(min(hi.coeffs())>=0,"remainder")
    log("permanent done")
    lead,cor=signed_linear(base,first,r)
    log("signed done",len(lead),len(cor))
    dd=sum((Poly([abs(v) for v in p.coeffs()]) for p in cor),Poly())
    loss=hi+dd
    sg=-1 if side=="u" else 1
    e=len(lead)-1
    tot=fac(e)
    ok=True
    for i in range(e+1):
        val=sum((p*(tot//comb(e,k)*comb(i,k)) for k,p in enumerate(lead[:i+1])),Poly())*sg
        q=val-loss*tot
        log(side,i,"leading,abs-first,tail bit sizes at 1",*[int(x).bit_length() for x in (val(1),dd(1)*tot,hi(1)*tot)])
        ok=positive(q,(side,i)) and ok
    return ok

if __name__=="__main__":
    check_tails()
    checks=[proof(t) for t in ("u","y")]
    require(all(checks),"inconclusive")
    log("PASS both strips")

