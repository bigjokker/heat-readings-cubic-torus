"""Independent exact compact test for orders 1 to 5. Python 3.11, python-flint.
No field reconstruction or root-of-unity computations. Every sign is exact.
"""
import sys
from math import comb, factorial, isqrt, prod
from fractions import Fraction as F
from itertools import permutations
from time import perf_counter
import flint
from flint import fmpz_poly as Poly

flint.ctx.threads = 1
N = 1320
Q = F(18,25)
rho = F(19,20)
R = 5
q = Poly([0,1])
start = perf_counter()

def check(x,s):
    if not x: raise ArithmeticError(s)

def log(*args):
    print(round(perf_counter()-start,2), *args, flush=True)

def h(r):return r*(r+1)//2
def angle_degree(r):return isqrt(r*r*N)-h(r)
def mul(a,b):return a.mul_low(b,N+1)
def D(a):return -a.derivative().left_shift(1)

def numerators(z):
    # B_a is the ordinary spatial derivative of B at an integer z.
    B = [Poly([1])] + [Poly() for i in range(R)]
    for j in range(1,isqrt(N)+1):
        C=Poly.chebyshev_t(j)
        for a in range(R+1):
            B[a][j*j]=2*C(z)
            C=C.derivative()
    T=B[0]
    DT=D(T)
    P=[Poly([1])]
    for i in range(R-1):P.append(mul(P[-1],T))
    # L[a] = B^(a-1) times B_a. W[a] = B^a times spatial derivative a of log B.
    L=[None]+[mul(P[a-1],B[a]) for a in range(1,R+1)]
    W=[None]
    matrix=[]
    for a in range(1,R+1):
        w=L[a]
        for k in range(1,a):
            w=w-comb(a-1,k-1)*mul(W[k],L[a-k])
        W.append(w)
        row=[w]
        for j in range(1,R):
            w=mul(D(w),T)-(a+j-1)*mul(w,DT)
            row.append(w)
        matrix.append(row)
    # Expansion by the last row of each leading minor.
    minors={():Poly([1])}
    for a in range(R):
        from itertools import combinations
        add={}
        for J in combinations(range(R),a+1):
            val=Poly()
            for i,j in enumerate(J):
                t=mul(minors[J[:i]+J[i+1:]],matrix[a][j])
                val=val-t if (a+i)%2 else val+t
            add[J]=val
        minors=add
        r=a+1
        p=add[tuple(range(r))]
        check(p.truncate(h(r)).is_zero(),'order of vanishing')
        lead=prod(2**(i+1)*factorial(i)**2 for i in range(r))
        check(p[h(r)]==lead,'leading coefficient')
        yield p.right_shift(h(r))

def interpolation(L,values):
    # Integer Newton divided differences on consecutive nodes.
    lo = -(L//2)
    vals = [values[x] if x>=0 else values[-x](-q) for x in range(lo,lo+L+1)]
    newton=[vals[0]]
    for i in range(1,L+1):
        diff=[y-x for x,y in zip(vals,vals[1:])]
        vals=[x//i for x in diff]
        check(all(i*x==y for x,y in zip(vals,diff)),'Newton division')
        newton.append(vals[0])
    # Homogenize in x, z=(x-1)/(x+1), keeping the q coefficients.
    top=[newton[-1]]
    for i in range(L-1,-1,-1):
        c=lo+i
        top=[x*(-1-c)+y*(1-c)+newton[i]*comb(L-i,j)
             for j,(x,y) in enumerate(zip(top+[Poly()],[Poly()]+top))]
    check(top[0]==values[1](-q) and top[L]==values[1],'angular endpoints')
    return top

def tail(r):
    # All m>=1. Bound m^b <= b! * binom(m+b-1,b).
    a=25
    theta=1+2*(sum(rho**(i*i) for i in range(1,a+1))+rho**((a+1)**2)/(1-rho))
    check(theta<9,'theta cap')
    def entry(i,j):
        b=2*i+j+2
        return F(2**(i+1)*factorial(i),factorial(2*i+1))*factorial(b)*rho/(1-rho)**(b+1)
    norm=9**(r*r)*sum(prod(entry(i,p[i]) for i in range(r)) for p in permutations(range(r)))
    e=norm*(Q/rho)**(N+1)/Q**h(r)
    return e

def time_check(r,angular,sample=False):
    n=N-h(r)
    L=angle_degree(r)
    weights=[Q.numerator**i*Q.denominator**(n-i) for i in range(n+1)]
    bt=[comb(n,i) for i in range(n+1)]
    e=tail(r)
    check(e<F(1,10**35),'tail cap')
    guard=10**35
    hits=0
    low=None
    for j,a in enumerate(angular):
        if sample and j not in (0,L//2,L):continue
        scale=comb(L,j)*weights[0]
        poly=Poly([a[i]*weights[i] for i in range(n,-1,-1)])
        val=poly(q+1)
        check(val[n]==a[0]*weights[0] and val[0]==poly(1),'time endpoints')
        for i,c in enumerate(bt):
            y=int(val[n-i])*guard//(scale*c)
            if low is None or y<low[0]:low=y,j,i
            check(y>1,('tail-adjusted Bernstein',r,j,i,y))
            hits+=1
    log('order',r,'Bernstein',hits,'min units 1e-35 and location',low,
        'tail units <=', 1+e.numerator*guard//e.denominator)
    if not sample:check(hits==(L+1)*(n+1),'rectangle size')

def main():
    sample='--test' in sys.argv
    log('python-flint',flint.__version__,'sample',sample,'max q degree',N)
    for r in range(1,R+1):
        log('tail r',r,'rounded up times 1e60',1+int(tail(r)*10**60))
    M=(angle_degree(R)+1)//2
    rows=[[] for _ in range(R)]
    for i in ([0,1,2,M] if sample else range(M+1)):
        for j,f in enumerate(numerators(i)):rows[j].append(f)
        if sample or i%8==0 or i==M:log('computed from B at z =',i)
    if sample:
        for j in (0,):
            z=rows[j]
            while len(z)<(angle_degree(j+1)+1)//2+1:z.insert(-1,list(numerators(len(z)-1))[j])
            z[-1]=list(numerators(len(z)-1))[j]
            time_check(j+1,interpolation(angle_degree(j+1),z),True)
        log('Pilot only.')
        return
    for r in range(1,R+1):
        top=interpolation(angle_degree(r),rows[r-1])
        log('angular ready',r)
        time_check(r,top)
    log('PASS all compact orders through',R,'q <=',Q)

if __name__=='__main__':main()
