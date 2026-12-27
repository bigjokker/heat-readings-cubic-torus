"""An independent standard-library check of the cluster certificate.
Exact integer endpoints. Uses the finite formal expansion of log B,
the explicit monomial formula for T_n and the permutation determinant.
"""
from math import comb, factorial as fac
from fractions import Fraction
from itertools import permutations
Z="-0.1039009881603712323076382311830183214500012104648150518021047"
Q="0.3913019305035138012285028964456103438504339985622308232334549"

S=1<<600                 # all endpoints are integer multiples of 1/S
R=S>>140

def need(ok):
    if not ok: raise ArithmeticError("interval check failed")

class I:
    def __init__(self,l,h):
        self.l,self.h=l,h
        need(isinstance(l,int) and isinstance(h,int) and l<=h)
    def __add__(a,b):
        if isinstance(b,int): b=I(b*S,b*S)
        return I(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __neg__(a):
        return I(-a.h,-a.l)
    def __sub__(a,b):
        return a+(-b)
    def __rsub__(a,b):
        return (-a)+b
    def __mul__(a,b):
        if isinstance(b,int): return I(min(a.l*b,a.h*b),max(a.l*b,a.h*b))
        d=(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h)
        return I(min(d)//S,-((-max(d))//S))
    __rmul__=__mul__
    def __truediv__(a,n):
        need(isinstance(n,int) and n>0)
        return I(a.l//n,-((-a.h)//n))
    def reciprocal(a):
        need(a.l>0)
        return I(S*S//a.h,-((-S*S)//a.l))
    def norm(a):
        return max(abs(a.l),abs(a.h))
    def within(a,l,h):
        need(l*S<a.l<=a.h<h*S)

zero=I(0,0)
one=I(S,S)
def dec(x,r):
    k=Fraction(x)*S
    return I(int(k//1)-r,int(-((-k)//1))+r)

def powers(x,n):
    v=[one]
    for i in range(n): v.append(v[-1]*x)
    return v

def coeffs(z,q):
    need(-S<z.l<=z.h<S and 0<q.l<=q.h<S//2)
    p=powers(z,23)
    t=powers(q,23**2)
    row=[[zero]*8 for _ in range(9)]
    row[0][0]=one
    # Ordinary coefficients of B(z+X,t+Y).
    for n in range(1,24):
        a=[zero]*9
        for k in range(n//2+1):
            h=n-2*k
            # coefficient of z^h in 2*T_n
            c,rem=divmod(n*comb(n-k,k)*2**h,n-k)
            need(rem==0)
            for i in range(min(h,8)+1):
                a[i]+=p[h-i]*((-1)**k*c*comb(h,i))
        for j in range(8):
            y=t[n*n]*((-n*n)**j)/fac(j)
            for i in range(9): row[i][j]+=a[i]*y
    for i in range(9):
        for j in range(8):
            b=4*24**(2*(i+j))*(S>>576)
            row[i][j]+=I(-b,b)
    inv=row[0][0].reciprocal()
    return {(i,j):row[i][j]*inv for i in range(9) for j in range(8) if i+j}

def jets(r):
    U=coeffs(dec(Z,r),dec(Q,r))
    log={}
    power={(0,0):one}
    for n in range(1,16):
        out={}
        for (i,j),a in power.items():
            for (k,l),b in U.items():
                if i+k<=8 and j+l<=7:
                    key=(i+k,j+l)
                    out[key]=out.get(key,zero)+a*b
        power=out
        for key,v in power.items():
            log[key]=log.get(key,zero)+v*((-1)**(n+1))/n
    return [[log[i+1,j]*(fac(i+1)*fac(j)) for j in range(8)] for i in range(8)]

def det(M,rows="012345",cols="012345"):
    ans=zero
    for p in permutations(list(map(int,cols))):
        sg=(-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
        prod=one*sg
        for i,j in zip(rows,p): prod*=M[int(i)][j]
        ans+=prod
    return ans

def main():
    M=jets(0)
    need(4*det(M).norm()<125000*R)
    need(4*det(M,cols="012346").norm()<19000000*R)
    M=jets(R)
    need(det(M,"01234","01234").l>0)
    g=det(M,cols="012346")
    dz=det(M,"012346")
    gz=det(M,"012346","012346")
    gt=det(M,cols="012347")+det(M,cols="012356")
    c=det(M,"012347")/42-det(M,"012356")/30
    ct=det(M,"012347","012346")/42-det(M,"012356","012346")/30
    dz.within(-124692,-124691)
    gt.within(7399508,7399509)
    cross=dz*ct-gz*c
    cross.within(229308789484,229308789487)
    iq=dec(Q,R).reciprocal()
    a=(one+dz/125000).norm()+(g*iq/125000).norm()
    b=(gz/19000000).norm()+(one-gt*iq/19000000).norm()
    need(1000*a<3*S and 1000*b<115*S)
    for name,v in (("D_z",dz),("D_tt",gt),("width",cross)):
        print(name,"between",v.l//S,"and",-((-v.h)//S))
    print("PASS independent contraction, minors and width transversality")

if __name__=="__main__":
    main()
