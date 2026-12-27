"""Build the offline explorer from the two exact sets of rational centers.
All plotted data are illustrations. The arithmetic proof is in verify/.
"""
from decimal import Decimal as D, getcontext
from pathlib import Path
import json,sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'verify'))
from six_pairs import A,B
from seven_pair import X,Y,control,diff,F,S,E,C,R,check
getcontext().prec=85

def delta(z):
    return D(z.numerator)/z.denominator
def polynomials(row):
    ps=[]
    for z in row:
        x=delta(z)
        a,b=D(1),x
        t=[]
        for k in range(1,19):
            t.append(2*b)
            a,b=b,2*x*b-a
        ps.append(t)
    return ps
def H(weights,poly):
    product=D(1)
    for p in poly:
        product*=1+sum(w*x for w,x in zip(weights,p))
    return product
def make(k,U,V,power,step,num,lo,exact,extras):
    a,b=polynomials(U),polynomials(V)
    def point(y,test=False):
        t,q=(y,(-y).exp()) if k==6 else (-y.ln(),y)
        weights=[q**(j*j) for j in range(1,19)]
        h1,h2=H(weights,a),H(weights,b)
        v=h1-h2 if k==6 else h2-h1
        if test: assert abs(v)<D("1e-54")
        return [str(y.normalize()),format(t,'.10f'),format(h1,'.21f'),format(h2,'.21f'),
                format(v,'.8E'),float(v*D(10)**power),test]
    g=[point(lo+step*i,i in exact) for i in range(num)]
    result=dict(n=k,curve=g,spots=[point(D(x)) for x in extras],nodes=exact,
                anchors=[[format(delta(z),'.12f') for z in row] for row in (U,V)])
    print(k,min(x[5] for x in g),max(x[5] for x in g),[g[i][0] for i in exact],[(x[0],x[4]) for x in result["spots"]])
    return result

# Use the same rational estimates as the seven-reading proof for both extra times.
control()
for q, bound in ((F(1,4), F(19,10**10)), (F(1,10), F(266,10**9))):
    check(F(diff(q)[0],S**6) - 2*E - 12*C*R > bound, "extra time")
    print("Y - X at q =",q,"exceeds",bound)
data=[make(6,A,B,15,D(".0005"),321,D("1.245"),list(range(10,321,60)),["1.5","3.5"]),
      make(7,X,Y,15,D(".0002"),321,D(".338"),list(range(10,321,50)),["0.1","0.25"])]
if len(sys.argv)>1:
    html=(base/"viewer.in").read_text(encoding="utf-8")
    assert html.count("@@DATA@@")==1
    with open(base.parent/sys.argv[1],"x",encoding="utf-8",newline="\n") as f:
        f.write(html.replace("@@DATA@@",json.dumps(data,separators=(",",":"))))
