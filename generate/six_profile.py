"""Decimal illustration only. Each certificate is checked with exact arithmetic."""
from pathlib import Path
from decimal import Decimal as D, getcontext
import sys
base = Path(__file__).resolve().parent.parent
sys.path.insert(0,str(base/'verify'))
from six_pairs import A, B
getcontext().prec=70
def measure(t,point):
    q=(-t).exp()
    total=D(1)
    for x in point:
        z=D(x.numerator)/x.denominator
        a,b=D(1),z
        f=D(1)
        for n in range(1,15):
            f+=2*b*q**(n*n)
            a,b=b,2*z*b-a
        total*=f
    return total
if __name__=='__main__':
    for u in list(range(1240,1411,5))+[1500,2000,3500]:
        t=D(u)/1000
        print(u,format((measure(t,A)-measure(t,B))*D('1e15'),'.10E'))
