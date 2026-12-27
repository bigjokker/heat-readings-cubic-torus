"""Check that the six exact meetings near the two specified centres are crossings."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from six_pairs import A,B,F,weight,TIMES,prod,require,S,RAD,N,margins

def time_parts(t,v):
    p,r=F(S),F(0)
    aa,bb=F(1),v
    for n,e in enumerate(weight(t),1):
        p+=2*e*bb
        r-=2*n*n*e*bb
        aa,bb=bb,2*v*bb-aa
    return p//1,r//1

def deriv(t,z):
    vals=list(map(lambda v:time_parts(t,v),z))
    return F(sum(x[1]*prod(y[0] for j,y in enumerate(vals) if i!=j)
                 for i,x in enumerate(vals)),S**6)

if __name__=='__main__':
    margins()
    tail=4*N**6*F(1,3**(N*N))
    require(F(N+1,N)**6/3**(2*N+1)<F(1,2))
    require(2*sum(F(n**6,3**(n*n)) for n in range(1,N))+tail<3)
    E=tail+F(1+2*sum(n**6*(n*n+1) for n in range(1,N)),S)
    require(E<1 and 36*4**5*E<F(1,10**100))
    # Each centre moves by at most RAD per coordinate. Each derivative
    # has six summands, each with a mixed spatial bound 3^6 per coordinate.
    err=2*F(1,10**100)+2*6*6*3**6*RAD
    for i,t in enumerate(TIMES):
        d=deriv(t,A)-deriv(t,B)
        require((-1)**(i+1)*d-err>F(9,10**14))
        print(str(t),"signed slope times 10^15 in",int((d-err)*10**15//1),int((d+err)*10**15//1)+1)
    print("PASS six transverse crossings")
