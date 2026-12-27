"""Unbounded middle of the small-time argument. All decisions rational."""
from fractions import Fraction as F
from math import comb, factorial as fac, prod
from itertools import permutations

def require(test, msg):
    if not test: raise ArithmeticError(msg)

def mul(a,b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(6)]

def perm(A):
    return sum(prod(A[i][k] for i,k in enumerate(p)) for p in permutations(range(len(A))))

def upper(U,Y):
    # The region u>=U and y>=Y. R is evaluated at these lower endpoints.
    require(8<=U<=16 and Y>=6,'range')
    ep=F(46,125)
    require(ep*sum(F(1,fac(j)) for j in range(9))>1,'exponential')
    require(80*(16*20)**5*F(1,2**(6*19))<F(1,2**60),'tail')
    err=[[F(1,2**60)]*6 for _ in range(6)]
    for p in range(1,20,2):
        for l in range(1,20):
            if p*l>=20: continue
            for sign in (1,-1):
                b=sign*l
                R=(p*l-1)*U+l*(p-sign)*Y
                e=[F(abs(1-b)**i,fac(i)) for i in range(6)]
                g=[F(1,U**i) for i in range(6)]
                m=mul(e,g)
                for i in range(6):
                    err[i][0]+=2*(1+F(U,Y))*ep**(U+R)*m[i]
                if R==0: continue
                # 1+[R+(b-1)x]/(u+x)
                fr=mul([R,abs(1-b),0,0,0,0],[t/U for t in g])
                fr[0]+=1
                f=mul(e,fr)
                for j in range(1,6):
                    for i in range(6):
                        err[i][j]+=ep**R*f[i]
                    f=mul(f,[R,abs(b),0,0,0,0])
    return err

def check(U,Y,n,E):
    # a_i = [x^i] exp(x)(1-x/y)/(1+x/u)
    # min via Bernstein in 1/u and endpoints in 1/y
    def bs(i,h,d):
        return sum((-1)**j * (F(1,fac(i-j))-(d*F(1,Y*fac(i-j-1)) if j<i else 0))
                 * F(comb(h,j),comb(i,j)*U**j) for j in range(h+1))
    base=[[F(1,fac(i))]+[int(j==i) for j in range(n)] for i in range(n+1)]
    lo=1
    for i in range(n+1):
        cf=[bs(i,h,d) for h in range(i+1) for d in (0,1)]
        require(max(map(abs,cf))<=base[i][0],"column bound")
        if i==n: lo=min(cf)
    up=[[x+E[i][j] for j,x in enumerate(row)] for i,row in enumerate(base)]
    loss=perm(up)-perm(base)
    print("U Y r",U,Y,n+1,"leading times 10^9 >=",int(lo*10**9),"loss <=",int(loss*10**9)+1,
          "sign",lo>loss)
    return lo>loss

if __name__=="__main__":
    for U,Y in [(12,15),(15,8)]:
        require(check(U,Y,5,upper(U,Y)),"rank-six middle")
    print("PASS rank-six middle")
