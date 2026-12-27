"""Seven exactly specified heat times and two incompatible displacements on T^6.
Python 3 standard library. No optional libraries or files. Full integer arithmetic
for sign decisions, with rational bounds for the omitted terms.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import prod

CENTERS = (
    "-0.3988814179131395589891525361347609854603161250760866104901829208355273075651304441564",
    "-0.2476598546842156676958480831264447733623738788730646052529669645696003796116679594847",
    "-0.0065362311883546707152135570907454911459498843558708707423113868753181542083671181081",
    "0.0140797911574058260448120577626269422878745549433173341340414956658097284318650263689",
    "0.3438952625315709490581109549675135714720058916605602508157159211864714167187578097149",
    "0.4232566909320416300625883481416950355507777407499517402232827000062157568423169942483",
    "-0.4021921086831195988963201746130550624555514587508109927602256949897688212962132932738",
    "-0.2158962902199750065874947462151300507500090918884727812580468480881502207404802327600",
    "-0.1195025320237675199659993908445881091629484733403062990293076226148869176345855289513",
    "0.1973988273225404668761048757082806812067117004258657128337342980115307282343778717569",
    "0.2051007376404438274649358599096352758260649767739830128914546756584145684566806335964",
    "0.4632566909320416300625883481416950355507777407499517402232827000062157568423169942483",
)
X,Y = tuple(map(F,CENTERS[:6])),tuple(map(F,CENTERS[6:]))
FREE=(0,1,2,4,6,10,11)
S=10**110
N=21
R=F(1,10**40)
E=F(1,10**100)
C=5**6

def check(b,*msg):
    if not b: raise ArithmeticError(*msg)

def minor(A):
    n=len(A)
    @lru_cache(None)
    def step(cols):
        if not cols: return 1
        i=n-len(cols)
        return sum((-1)**k*A[i][col]*step(cols[:k]+cols[k+1:]) for k,col in enumerate(cols))
    return step(tuple(range(n)))

def control():
    top=N+1
    rho=F(1,2)
    tail=4*top**4*rho**(top*top)
    check(F(top+1,top)**4/2**(2*top+1)<F(1,2))
    check(1+2*sum(n**4*rho**(n*n) for n in range(1,top))+tail<5)
    # The unary sums are truncated exactly and rounded only at the end.
    check(tail+F(1,S)<1 and 36*6**5*(tail+F(1,S))<E)
    for P in (X,Y):
        check(P[0]-R>-1 and P[-1]+R<1)
        check(min(b-a for a,b in zip(P,P[1:]))>2*R)
    check(X[0]-Y[0]-2*R>F(3,1000))
    check(Y[3]-X[3]-2*R>F(18,100))

def unary(z,q):
    val,g,dt=F(1),F(0),F(0)
    a,b,da,db=1,z,0,1
    for n in range(1,N+1):
        w=2*q**(n*n)
        val+=w*b
        g+=w*db
        dt-=n*n*w*b
        a,b,da,db=b,2*z*b-a,db,2*b+2*z*db-da
    return tuple((v*S)//1 for v in (val,g,dt))

def output(P,q):
    a,b,c=zip(*(unary(x,q) for x in P))
    p=[prod(a[:j]+a[j+1:]) for j in range(6)]
    return prod(a),[p[j]*b[j] for j in range(6)],sum(p[j]*c[j] for j in range(6))

def diff(q):
    check(0<q<=F(1,2))
    a,b,c=output(X,q)
    x,y,z=output(Y,q)
    return x-a,[-k for k in b]+y,z-c

def test(A):
    # Bound the inverse infinity norm of A/S^6 from the unsigned cofactors.
    n=len(A)
    det=minor(A)
    check(det!=0)
    adj=max(sum(abs(minor([r[:j]+r[j+1:] for r in A[:i]+A[i+1:]]))
                for i in range(n)) for j in range(n))
    inv=F(S**6*adj,abs(det))
    check(inv*n*(E+12*C*R)<F(1,4),'inverse variation')
    return inv,(1 if det>0 else -1)

def main():
    control()
    rows=[diff(F(i,100)) for i in range(34,41)]
    res=F(max(abs(row[0]) for row in rows),S**6)+2*E
    M=[row[1] for row in rows]
    inv,sign=test([[r[j] for j in FREE] for r in M])
    check(res<F(1,10**80) and inv<10**14 and inv*res<R/4)
    print("residual < 1e-80, seven-column inverse <",inv//1+1,"sign",sign)
    # Prove regularity for both answers for each six-row restriction.
    regs=[]
    for k in range(7):
        regs.append([test([r[j:j+6] for i,r in enumerate(M) if i!=k]) for j in (0,6)])
    check(max(r[0] for pair in regs for r in pair)<3*10**19)
    print("largest six-row inverse <",max(r[0] for pair in regs for r in pair)//1+1)
    print("six-row signs by omitted nome",[(a[1],b[1]) for a,b in regs])
    slopes=[]
    for v,J,w in rows:
        s=F(w,S**6)
        loss=2*E+12*6*C*R
        check((-1)**len(slopes)*s-loss>F(8,10**14))
        slopes.append((int(10**18*(s-loss)//1),int(10**18*(s+loss)//1)+1))
    print("slope intervals times 1e18",slopes)
    gap=F(abs(diff(F(1,10))[0]),S**6)-2*E-12*C*R
    check(gap>F(266,10**9))
    print("additional reading at log(10), gap times 1e9 >",int(10**9*gap))
    print("PASS seven readings, distinct displacements, all crossings transverse")

if __name__=="__main__":
    main()
