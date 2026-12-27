"""Interval certificate for a seven-reading ambiguity on a six-dimensional cube.
Use Python 3 and python-flint. No input data files or floating-point sign tests.
"""
from math import comb

def mixed(z,q,N,err):
    # d_z^i d_t^j B and K=B_z/B at q=exp(-t).
    A=[[0]*8 for _ in range(9)]
    A[0][0]=1
    prev,cur=[1]+[0]*8,[z,1]+[0]*7
    for n in range(1,N+1):
        p=2*q**(n*n)
        for j in range(8):
            for i in range(9):
                A[i][j]+=p*cur[i]
            p*=-(n*n)
        prev,cur=cur,[2*z*cur[i]+2*i*cur[i-1]-prev[i] for i in range(9)]
    for i in range(9):
        for j in range(8):
            A[i][j]+=err(i,j)
    M=[[0]*8 for _ in range(8)]
    for i in range(8):
        for j in range(8):
            M[i][j]=(A[i+1][j]-sum(comb(i,a)*comb(j,b)*A[a][b]*M[i-a][j-b]
                for a in range(i+1) for b in range(j+1) if a+b))/A[0][0]
    return M

R=(0,1,2,3,4,5)
S=(0,1,2,3,4,6)
U=(0,1,2,3,4,7)
V=(0,1,2,3,5,6)

def minors(M,det):
    def D(I,J):
        return det([[M[i][j] for j in J] for i in I])
    d,dt,dz,dzt=D(R,R),D(R,S),D(S,R),D(S,S)
    dtt=D(R,U)+D(R,V)
    c=D(U,R)/42-D(V,R)/30
    ct=D(U,S)/42-D(V,S)/30
    return d,dt,dz,dzt,dtt,c,ct,dz*ct-dzt*c

from flint import arb, arb_mat, ctx
ctx.prec=448
ctx.threads=1
Z="-0.1039009881603712323076382311830183214500012104648150518021047"
Q="0.3913019305035138012285028964456103438504339985622308232334549"
RADIUS=arb(2)**-140

def ball_jets(z,q):
    assert abs(z)<1 and 0<q<arb(1)/2
    def err(i,j):
        return arb(0, arb(4*24**(2*(i+j))) * arb(2)**-576)
    M=mixed(z,q,23,err)
    assert arb_mat([row[:5] for row in M[:5]]).det()>0
    return minors(M,lambda a:arb_mat(a).det())

def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    z,q=arb(Z),arb(Q)
    dz0,dq0=-125000,-19000000
    f,g,*_=ball_jets(z,q)
    assert abs(f/dz0)<RADIUS/4 and abs(g/dq0)<RADIUS/4
    z+=arb(0,RADIUS)
    q+=arb(0,RADIUS)
    f,g,fz,gz,gt,c,ct,trans=ball_jets(z,q)
    # g = d_t f, hence d_q f = -g/q and d_q g = -gt/q.
    r1=abs(1-fz/dz0)+abs(g/(q*dz0))
    r2=abs(gz/dq0)+abs(1+gt/(q*dq0))
    assert r1<arb(3)/1000 and r2<arb(115)/1000
    assert -124692<fz<-124691 and 7399508<gt<7399509
    assert 229308789484<trans<229308789487
    print("Newton row bounds", r1.str(8),r2.str(8))
    print("Delta_z, Delta_tt, width test", fz.str(13),gt.str(13),trans.str(14))
    print("PASS 7 readings in dimension 6")

if __name__=="__main__":
    main()
