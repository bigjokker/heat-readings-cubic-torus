"""Direct exact alternative to the short-time sign tests for orders 1 through 5.
Run with python -I -B verify/cube_strips.py. Requires python-flint.
No sampling of the kernel. Floating point is used only for timing.
"""
from fractions import Fraction as F
from itertools import product
from math import comb as C, factorial as fac, prod
from time import perf_counter
import flint
from flint import fmpz_poly as P

flint.ctx.threads = 1
start=perf_counter()
N=160
U,Y,A=9,7,30
T=F(94,10**15)
# One denominator clears both ends, including all derivatives.
L=fac(2*N+1)*A*4**N*(10**15)**11
def check(ok,*msg):
    if not ok: raise ArithmeticError(msg)

def log(*args):print(round(perf_counter()-start,2), *args,flush=True)

def clear(x):
    w=x*L
    check(w.denominator==1,"denominator")
    return w.numerator

def perm(cols,r):
    # Inclusion-exclusion over column sets, valid for polynomials or rationals.
    y=0
    for bits in product((0,1),repeat=r):
        if not any(bits): continue
        y+=(-1)**(r-sum(bits))*prod(
            sum(cols[j][i] for j in range(r) if bits[j]) for i in range(r))
    return y

def middle():
    rho=F(36788,100000)
    check(rho*sum(F(1,fac(k)) for k in range(15))>1,'e^-1')
    check(F(4*20*(16*20)**5,2**(6*19))<F(1,2**60),'middle tail')
    for u,y in ((9,20),(10,15),(15,7)):
        e=[[F(1,2**60) for _ in range(5)] for _ in range(5)]
        for k in range(1,20):
            for l in range(1,k+1):
                if k%l or (k//l)%2==0:continue
                for b in (l,-l):
                    R=(k-1)*u+(k-b)*y
                    d=abs(1-b)
                    # e^{d x} and e^{d x}/(1-x/u).
                    ex=[F(d**i,fac(i)) for i in range(5)]
                    h=[sum(ex[j]/u**(i-j) for j in range(i+1)) for i in range(5)]
                    for i in range(5):
                        e[0][i]+=2*(1+F(u,y))*rho**(u+R)*h[i]
                    if not R:continue
                    z=[ex[i]+(R*h[i]+(d*h[i-1] if i else 0))/u for i in range(5)]
                    for j in range(4):
                        f=[C(j,a)*R**(j-a)*l**a for a in range(j+1)]
                        for i in range(5):
                            e[j+1][i]+=rho**R*sum(f[a]*z[i-a] for a in range(min(i,j)+1))
        margins=[]
        for n in range(5):
            lo=sum(F((-1)**j*(y-n+j),fac(n-j)*y*u**j) for j in range(n+1))
            base=[[F(1,fac(i)) for i in range(n+1)]]
            base+=[[int(i==j) for i in range(n+1)] for j in range(n)]
            hi=[[v+e[j][i] for i,v in enumerate(col)] for j,col in enumerate(base)]
            margin=lo+perm(base,n+1)-perm(hi,n+1)
            check(margin>0,u,y,n+1)
            margins.append(int(margin*10**9))
        log('middle',u,y,'lower gaps times 10^9',margins)

def tails():
    check(sum(F(A**j,fac(j)) for j in range(100))*T>1,'e^-30')
    check(8**8*fac(8)<2**40 and F(9,2)*F(8,7)*5<26,'powers')
    check(F(6,5)**6*F(3,8)**10<F(1,2),'ratio')
    # Bounds after summing in the spatial powers, then in m.
    t=2**50*(17**6*F(3,8)**190+F(5**6*3**52,2**322))
    check(2*t<F(1,2**135),'tail')
    check(L%(1<<135)==0,'scale')

def dc(p,r):
    # Ordinary derivative rows. This avoids divided derivative arithmetic.
    c=[p]
    for _ in range(1,r):c.append(c[-1].derivative())
    return c

def det(cols):
    # Fraction-free elimination of the square matrix. Transposition is harmless.
    m=[list(x) for x in cols]
    old=P([1])
    for i in range(len(m)-1):
        pivot=m[i][i]
        check(pivot,'pivot',i)
        for j in range(i+1,len(m)):
            for k in range(i+1,len(m)):
                top=pivot*m[j][k]-m[i][k]*m[j][i]
                v,rem=divmod(top,old)
                check(not rem,'division',i,j,k)
                m[j][k]=v
        old=pivot
    return m[-1][-1]

def tanh_numbers():
    # Exponential coefficients via tanh(w)*cosh(w)=sinh(w).
    t=[]
    for i in range(N+1):t.append(1-sum(C(2*i+1,2*j+1)*c for j,c in enumerate(t)))
    check(t[:5]==[1,-2,16,-272,7936],'tanh')
    return t

def cosh_power(r):
    vals=[]
    for i in range(N+1):
        a=sum(C(r,j)*(r-2*j)**(2*i) for j in range(r+1))
        check(a%(2**r)==0,'cosh')
        vals.append(a//(2**r))
    return vals

def leading_ends(side,r,j,t,f):
    # Return both endpoints, equal for constant columns.
    a,b=[],[]
    for n in range(N+1):
        s=2*n+1
        if side=='u':
            v=sum(C(s,2*k+1)*t[k]*(2*k+1)**j*f[n-k] for k in range(n+1))
            w=v-(F(2*s*f[n],A) if j==0 else 0)
            mult=F(U**(2*n),4**n*fac(s))
        elif j==0:
            v=w=int(n==0)
            mult=F(1)
        else:
            v=C(s,j-1)*fac(j-1)
            w=v-F(C(s,j)*fac(j),A)
            mult=F(Y**(2*n),fac(s))
        a.append(clear(mult*v))
        b.append(clear(mult*w))
    return a,b

def error(side,r,j):
    # Absolute group bounds. All coefficients are scaled exactly.
    out=[]
    for n in range(N+1):
        s=2*n+1
        num=F(0)
        if side=='u':
            for m in (2,4,6,8,10):
                a=fac(j)*(s+m*A)**j*(m+1)*(r+m)**s
                b=F(2*s*(r+m)**(s-1),A) if not j else 0
                num+=C(m//2+r-1,r-1)*(a+b)*T**m
            num*=F(U**(2*n),4**n)
        else:
            for m in range(1,12):
                if not j: k=4*A*m**(s+1)
                else: k=(m+1)**(s+1)*(s+m*A)**(j-1)*(1+F(s+m*A,A))
                num+=T**m*k
            num*=Y**(2*n)
        out.append(clear(num/fac(s)))
    return out

def ends(side,r,t):
    f=cosh_power(r)
    B,H,W=[],[],[]
    for j in range(r):
        x,y=leading_ends(side,r,j,t,f)
        u=dc(P(x),r)
        W.append([u] if x==y else [u,dc(P(y),r)])
        a=[max(abs(i),abs(k)) for i,k in zip(x,y)]
        B.append(dc(P(a),r))
        E=dc(P([i+e for i,e in zip(a,error(side,r,j))]),r)
        H.append([w+clear(F(fac(i),2**135)) for i,w in enumerate(E)])
    loss=perm(H,r)-perm(B,r)
    check(all(c>=0 for c in loss),'loss coefficients')
    b=sum(len(c)-1 for c in W)
    sums=[P() for _ in range(b+1)]
    sg=(-1)**C(r,2) if side=='u' else 1
    for v in product(*(range(len(c)) for c in W)):
        sums[sum(v)]+=sg*det([c[k] for c,k in zip(W,v)])
    total=0
    gains=[]
    for i,d in enumerate(sums):
        bound=C(b,i)*loss
        p=d-bound
        deg=p.degree()
        # (1+x)^deg p(x/(1+x)) via translation of the reverse polynomial.
        bern=P(list(p)[::-1])(P([1,1]))
        check(bern.degree()==deg and all(c>0 for c in bern),'Bernstein',side,r,i)
        gains.append(int(1000*p(1)//bound(1)))
        total+=deg+1
    log('strip',side,r,'positive coefficients',total,'gap/loss at x=1 times 1000',gains)
    return total

if __name__=='__main__':
    tails()
    middle()
    t=tanh_numbers()
    total=sum(ends(side,r,t) for r in range(1,6) for side in ('u','y'))
    log('PASS all three regions. Endpoint coefficients tested',total)
