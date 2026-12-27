"""Two regular solutions of the same d=6 heat experiment.
The decimal inputs in A are exact. B is a rational centre for a proved
answer near it. No approximate root finder.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,prod

A=list(map(F,["0.0176113293","0.23326292","0.4483307165","0.6649581005","0.8289296744","0.9701820655"]))
B=list(map(F,[
    "0.0183348593474884980881574124123815610013172303723996496023945",
    "0.227164214176441704764536434749034437106920863756054194244275",
    "0.473697915778145393318217812755725362999080135818504387605376",
    "0.62233154263736846373394943925540993316588552991066680613517",
    "0.870609898018473130550780689988415077364902087812807545587212",
    "0.951135565942594524739819102419691087275310949901773009648499"
]))
TIMES=[F(125+3*i,100) for i in range(6)]
S=10**120
N=17
RAD=F(1,10**31)
ERR=F(1,10**102)

def require(b):
    if not b: raise ArithmeticError("failed certificate check")

def det(M):
    n=len(M)
    @lru_cache(None)
    def minor(cols):
        if not cols:return 1
        i=n-len(cols)
        return sum((-1)**h*M[i][j]*minor(cols[:h]+cols[h+1:]) for h,j in enumerate(cols))
    return minor(tuple(range(n)))

def rowsums(M):
    return max(sum(abs(a) for a in row) for row in M)

@lru_cache(None)
def weight(t):
    # Return integer approximations S*exp(-t*n^2).
    term=e=F(1)
    for j in range(1,161):
        term*=t/j
        e+=term
    tail=term*t/161/(1-t/162)
    require(0<t<4 and e>3 and 0<tail<F(1,S))
    return [(S/e**(n*n))//1 for n in range(1,N)]

def margins():
    # On [-1,1], |T_n|, |T'_n|, |T''_n| <= n^4 for n>=1.
    # Each weight error <= (n^2 + 1)/S by telescoping the powers.
    tail=4*N**4*F(1,3**(N*N))
    require(F(N+1,N)**4/3**(2*N+1)<F(1,2))
    require(1+2*sum(F(n**4,3**(n*n)) for n in range(1,N))+tail<3)
    err=tail+F(1+2*sum(n**4*(1+n*n) for n in range(1,N)),S)
    require(err<1 and 6*4**5*err<ERR)
    for z in (A,B):
        require(-1<z[0]-RAD and z[-1]+RAD<1)
        require(all(x+2*RAD<y for x,y in zip(z,z[1:])))
    require(B[0]-A[0]>F(7,10000)+2*RAD)

def univariate(t,z):
    a,b,c,d=F(1),z,F(0),F(1)
    f,g=F(S),F(0)
    for qn in weight(t):
        f+=2*qn*b
        g+=2*qn*d
        a,b,c,d=b,2*z*b-a,d,2*b+2*z*d-c
    return f//1,g//1

def data(t,z):
    f,g=zip(*(univariate(t,v) for v in z))
    p=prod(f)
    return p,[g[j]*prod(f[:j]+f[j+1:]) for j in range(6)]

def jac(z):
    V,M=zip(*(data(t,z) for t in TIMES))
    D=det(M)
    require(D!=0)
    cof=[[det([row[:j]+row[j+1:] for row in M[:i]+M[i+1:]])
              for i in range(6)] for j in range(6)]
    # Signs are irrelevant to the infinity norm of adj(M).
    op=F(S**6*rowsums(cof),abs(D))
    require(op<10**20)
    # At any point in the box, each Hessian entry is at most 3^6.
    require(op*6*(ERR+6*3**6*RAD)<F(1,4))
    print("det times 10^42, rounded down",D*10**42//S**36,
          "inverse norm <=",op//1+1)
    return V,op,D

if __name__=="__main__":
    margins()
    va,a,da=jac(A)
    vb,b,db=jac(B)
    require(da>0>db)
    residual=F(max(abs(v-w) for v,w in zip(va,vb)),S**6)+2*ERR
    require(residual<F(1,10**56) and b*residual<RAD/4)
    # Room for a common perturbation of the six rescaled readings.
    require(max(a,b)*F(1,10**54)<RAD/4)
    for t in (F(3,2),F(7,2)):
        gap=F(abs(data(t,A)[0]-data(t,B)[0]),S**6)
        lower=gap-2*ERR-12*3**6*RAD
        require(lower>F(1,10**13))
        print("extra t",t,"rescaled gap times 10^15 >",lower*10**15//1)
    print("PASS. Two regular answers on open data. A fixed seventh time separates these boxes.")
