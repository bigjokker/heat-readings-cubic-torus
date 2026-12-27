"""A small vector figure for the paper. Decimal illustration only."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from six_profile import D, A, B, measure
def val(m):
    return float((measure(m/1000,A)-measure(m/1000,B))*D("1e15"))
def axis(x,y):
    return (float(x-1245)*2.2, 68+9*y)
def coord(x,y):
    return "(%.3f,%.3f)"%axis(x,y)
def make():
    yield r'\setlength{\unitlength}{1pt}\begin{picture}(391,196)(-26,-13)'
    yield r'\color{rulegray}\linethickness{0.35pt}'
    for y in [-6,-3,0,3,6,9]:
        yield r'\put'+coord(1245,y)+r'{\line(1,0){352}}'
        yield r'\put'+coord(1242,y)+r'{\makebox(0,0)[r]{\color{ink}\scriptsize $%d$}}'%y
    for m in range(1250,1401,30):
        yield r'\put'+coord(m,-7)+r'{\line(0,1){163}}'
        yield r'\put'+coord(m,-8)+r'{\makebox(0,0){\color{ink}\small $%.2f$}}'%(m/1000)
    yield r'\color{ink}\put(0,68){\line(1,0){352}}'
    yield r'\put(0,175){\makebox(0,0)[l]{\small $10^{15}(H_X(t)-H_Y(t))$}}'
    yield r'\put(362,-4){\makebox(0,0)[l]{\small $t$}}'
    yield r'\color{accent}\linethickness{1.2pt}'
    for m in range(1245,1405,2):
        a,b,c=map(val,[D(m),D(m+1),D(m+2)])
        yield r'\qbezier[36]'+coord(m,a)+coord(m+1,2*b-(a+c)/2)+coord(m+2,c)
    for m in range(1250,1401,30):
        yield r'\put'+coord(m,0)+r'{\color{white}\makebox(0,0){\rule{7pt}{7pt}}}'
        yield r'\put'+coord(m,0)+r'{\color{rust}\makebox(0,0){\rule{4.8pt}{4.8pt}}}'
    yield r'\end{picture}'
if __name__=="__main__":
    print("\n".join(make()))
