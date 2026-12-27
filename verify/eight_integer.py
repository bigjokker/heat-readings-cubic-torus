"""Integer certificate for the angular and time test in EIGHT.

python -I -B eight_integer.py
All arithmetic for the certificate is integer arithmetic. Set flint.ctx.threads
to 1 for a reproducible resource footprint. Timings are purely informational.
"""
from __future__ import annotations

import sys
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial
from time import monotonic

import flint
from flint import fmpz_poly as Poly
flint.ctx.threads = 1

H, HALF, D, BITS = 2000, 40, 20, 384
ONE = 1 << BITS
N, K = 18, 13
BANDS = ((466, 600, 24, 155), (600, 680, 20, 120), (680, 796, 18, 113))
if not __debug__:
    raise RuntimeError('Assertions must be enabled')


def cheb():
    x = Poly([-1, 2])
    p, f = Poly([1]), x
    yield p
    for _ in range(D):
        yield f
        p, f = f, 2*x*f-p


CHEB = list(cheb())


def row_polys(n):
    """Rounded power coefficients in y=(1+x)/2 at q=n/H. Each jet uses
    its actual first and second derivatives, without factorials.
    The two quotient polynomials use B_D(x) - B_D(-cosh t).
    """
    assert 0 < n < H
    m = D*(D+1)
    den = H**m
    terms = [2 * n**(i*i) * H**(m-i*i) * CHEB[i] for i in range(1,D+1)]
    bd = [sum((-i*i)**j * a for i,a in enumerate(terms,1)) for j in range(8)]
    bd[0] += den

    def fixed(p):
        return Poly([(int(v) << BITS)//den for v in p])

    div = Poly([(H-n)**2, 4*n*H])
    residue = (-1)**D * n**m
    quotient = (bd[0]-residue) // div
    assert quotient*div == bd[0]-residue
    sm = fixed((H*H-n*n)*quotient)
    cm = fixed((H*H+n*n)*quotient)
    assert all((p.derivative()//2)*2 == p.derivative() for p in bd)
    bz = [fixed(p.derivative()//2) for p in bd]
    b = [fixed(p) for p in bd]
    powers = [Poly([1])]
    for j in range(8):
        powers.append(powers[-1]*b[0])
    w = []
    for j in range(8):
        u = bz[j]*powers[j]
        for a in range(1,j+1):
            u -= comb(j,a)*b[a]*w[j-a]*powers[a-1]
        w.append(u)
    cols = []
    for j in range(6):
        z = w[j]*powers[7-j]
        g = (w[j+1]+8*sm*w[j])*powers[6-j]
        f = (w[j+2]+16*sm*w[j+1]+(8*cm*b[0]+56*sm*sm)*w[j])*powers[5-j]
        assert max(z.degree(),g.degree(),f.degree()) <= 8*D-1
        cols.append([(int(z[i]) >> (7*BITS), int(g[i]) >> (7*BITS),
                      int(f[i]) >> (7*BITS)) for i in range(8*D)])
    return list(zip(*cols))


def weights(n,A,B):
    """The three coefficients of the time differential operator times
    4 q^2 (1-q^2)^2. Each is a quadratic in the last homogeneous
    coordinate, stored in ascending powers, at common scale H^8.
    """
    e = Poly([1,1])
    h = H*H - n*n
    g = H*H + n*n
    p = Poly([(H-n)**2, (H+n)**2])
    l = A*h - 40*g
    v = 80*n*n*H*H + 400*g*g - 20*A*h*g + B*h*h
    w0 = v*p*p - 8*h*h*(g+l)*p*e + 72*h**4*e*e
    w1 = h*l*p*p - 16*h**3*p*e
    w2 = h*h*p*p
    return [tuple(int(a[i]) for a in (w0,w1,w2)) for i in range(3)]


def top_rows(R):
    """Entrywise upper bounds after charging the horizontal overflow.
    Index i from 0 to 5. Only the rows strictly past K+i are charged.
    """
    ret = []
    for i in range(6):
        sums = [[0]*3 for _ in range(6)]
        for l in range(K+i+1,len(R)):
            w = comb(l-K,i)
            for a,(x,y,z) in zip(sums,R[l]):
                a[0] += w*abs(x)
                a[1] += w*abs(y)
                a[2] += w*abs(z)
        ret.append(sums)
    return ret


def programs():
    # Expansion by the last row. Omit alternating signs for permanents.
    yield ()
    for k in range(1,7):
        nums = {a:i for i,a in enumerate(combinations(range(6),k-1))}
        yield tuple(tuple((nums[a[:i]+a[i+1:]], j, (-1)**(k-1-i))
                          for i,j in enumerate(a))
                    for a in combinations(range(6),k))


PROG = list(programs())


def extend(prev,row,program):
    out = []
    for group in program:
        x = y = z = 0
        for i,j,sign in group:
            a,b,c = prev[i]
            d,e,f = row[j]
            if sign == 1:
                x += a*d
                y += a*e+b*d
                z += a*f+2*b*e+c*d
            else:
                x -= a*d
                y -= a*e+b*d
                z -= a*f+2*b*e+c*d
        out.append((x,y,z))
    return out


def suffix_perms(high):
    out = [[(1,0,0)]]
    for j in range(1,7):
        prog = [[(a,b,1) for a,b,_ in p] for p in PROG[j]]
        out.append(extend(out[-1],high[6-j],prog))
    return out


def price(prefix,suffix,C):
    a,b,c = C
    return sum(abs(x*a+y*b+z*c)*u + abs(x*b+2*y*c)*v + abs(x*c)*w
               for (x,y,z),(u,v,w) in zip(prefix,reversed(suffix)))


POWER_ROWS = [list(combinations(range(K+k),k)) for k in range(7)]
INDEX = [{a:i for i,a in enumerate(L)} for L in POWER_ROWS]
PARENT = [None] + [[(INDEX[k-1][x[:-1]],x[-1]) for x in POWER_ROWS[k]]
                    for k in range(1,7)]
CAPS = [[INDEX[6][a+tuple(range(K+j,K+6))] for a in POWER_ROWS[j]]
        for j in range(6)]


def clipped(R,C):
    """Returns the signed core and a pointwise unsigned majorant for
    the dropped terms, on the same 6-variable Schur basis.
    """
    right = suffix_perms(top_rows(R))
    err = [[0]*3 for _ in POWER_ROWS[6]]
    left = [[(1,0,0)]]
    for j in range(6):
        for dest,v in zip(CAPS[j],left):
            dst = err[dest]
            for i,c in enumerate(C):
                dst[i] += price(v,right[6-j],c)
        left = [extend(left[p],R[l],PROG[j+1]) for p,l in PARENT[j+1]]
    core = []
    for ((x,y,z),) in left:
        core.append([a*x+b*y+c*z for a,b,c in C])
    return core,err


# Positive transforms of the clipped coefficients. Pack the two endpoints
# and all powers of the last angular variable in one signed integer.
SCALE = 1 << 124
DEN = H**8 * ONE**6
WIDTH = 288
BASE = 1 << WIDTH
SHIFT = 2*WIDTH
I5 = list(combinations(range(N),5))
PART = [tuple(a-i for i,a in enumerate(v)) for v in I5]


def schur_at_ones(L):
    # s_lambda(1,...,1), with ascending staircase-shifted L
    num = den = 1
    for i,a in enumerate(L):
        for j,b in enumerate(L[:i]):
            num *= a-b
            den *= i-j
    assert num % den == 0
    return num//den


# Total output at all u_i=1 when all input coefficients are 1.
MASS = 3*sum(schur_at_ones(L) << (6*K+15-sum(L)) for L in POWER_ROWS[6])


def anchors():
    d = []
    for i in range(N):
        r = []
        for a,L in enumerate(POWER_ROWS[6]):
            if i in L and i+1 not in L:
                j = L.index(i)
                r.append((a, INDEX[6][L[:j]+(i+1,)+L[j+1:]]))
        d.append(r)
    return d


def branching():
    # Use each interlacing pair exactly once, exponent sum(L)-sum(I)-5.
    rows = []
    count = 0
    for I in I5:
        bins = [[] for _ in range(K+1)]
        ranges = [range(a+1,b+1) for a,b in zip((-1,)+I,I+(N,))]
        v = sum(I)+5
        for L in product(*ranges):
            j = sum(L)-v
            assert 0 <= j <= K
            bins[j].append(INDEX[6][L])
            count += 1
        rows.append([tuple(b) for b in reversed(bins)])
    assert count == comb(N+6,11)
    return rows


def kostka():
    # Multiplicity of a fixed sorted content, via horizontal strips.
    @lru_cache(None)
    def step(lam):
        if len(lam)==1:
            return {lam:1}
        d = {}
        for mu in product(*(range(a,b+1) for a,b in zip(lam,lam[1:]))):
            last = sum(lam)-sum(mu)
            for tau,r in step(mu).items():
                if tau[-1]<=last:
                    k = tau+(last,)
                    d[k] = d.get(k,0)+r
        return d

    code = {a:i for i,a in enumerate(PART)}
    inv = [[] for _ in PART]
    for i,lam in enumerate(PART):
        for tau,w in step.__wrapped__(lam).items():
            inv[code[tau]].append((i,w))
    step.cache_clear()
    return inv


def compile_tables():
    return anchors(), branching(), kostka()


def pack(core,error):
    big = 0
    vals = []
    for row,rad in zip(core,error):
        b = 0
        for d,e in reversed(list(zip(row,rad))):
            assert e>=0
            lo = (d-e)*SCALE//DEN
            hi = -((-d-e)*SCALE//DEN)
            big = max(big,-lo,hi)
            b = (b << SHIFT) + (hi << WIDTH) + lo
        vals.append(b)
    assert 2*big*MASS < BASE
    return vals


def change_basis(V,tables):
    # Exterior Pascal matrix, then one-variable branching, then the
    # ordinary monomial expansion on the five symmetric variables.
    moves,branch,kon = tables
    for n in range(N):
        for i in range(n,-1,-1):
            for src,dst in moves[i]:
                V[dst] += V[src]
    W = []
    for row in branch:
        p = 0
        for B in row:
            p = (p << SHIFT) + sum(V[t] for t in B)
        W.append(p)
    return [sum(m*W[h] for h,m in group) for group in kon]


def decode(p):
    pairs = []
    for _ in range(K+3):
        l = (p + BASE//2) % BASE - BASE//2
        p = (p-l) >> WIDTH
        r = (p + BASE//2) % BASE - BASE//2
        p = (p-r) >> WIDTH
        assert l<=r
        pairs.append((l,r))
    assert p==0
    return pairs


def coeffs(n,A,B,tables):
    core,err = clipped(row_polys(n),weights(n,A,B))
    data = pack(core,err)
    del core,err
    out = change_basis(data,tables)
    return [pair for p in out for pair in decode(p)]


def standards():
    for lam in PART:
        m = 1
        for l in lam:
            m *= comb(K,l)
        for i in range(K+3):
            yield m * comb(K+2,i)


STD = list(standards())


def check_middle(val,prev):
    assert len(val) == len(STD)
    for (l,r),w in zip(val,STD):
        assert l*10**8 >= SCALE*w
    if prev:
        for (a,b),(c,d) in zip(prev,val):
            assert 6*d<=7*a and 6*b<=7*c


def check_margin(val,edge,j):
    a,b = 7**j, 6**j
    c = 2*b-a
    for (l,r),(L,U) in zip(val,edge):
        assert b*r <= a*L and b*l >= c*(U if c>=0 else L)


def run_band(ix,tables,trace=False):
    a,b,A,B = BANDS[ix]
    start = monotonic()
    old = first = None
    for n in range(a,b+1):
        cur = coeffs(n,A,B,tables)
        check_middle(cur,old)
        if n==a:
            first = cur
        old = cur
        if trace or n==a or n==b or (n-a)%20==0:
            print('grid',ix,n,'of',b,'elapsed',round(monotonic()-start,2),flush=True)
    for end,sgn,ref in ((a,-1,first),(b,1,old)):
        for j in range(1,HALF):
            cur = coeffs(end+sgn*j,A,B,tables)
            check_margin(cur,ref,j)
            if trace or j in (1,HALF-1) or j%20==0:
                print('outer',ix,end,sgn*j,'elapsed',round(monotonic()-start,2),flush=True)
    print('PASS band',ix,BANDS[ix],b-a+2*HALF-1,'nodes',flush=True)


def main(argv):
    t = monotonic()
    print('H, HALF, D, BITS, N, K, WIDTH',H,HALF,D,BITS,N,K,WIDTH,flush=True)
    tables = compile_tables()
    print('MASS',MASS,'count',len(STD),'compiled',round(monotonic()-t,2),flush=True)
    if argv==['--smoke']:
        for n,A,B in ((796,18,113),(600,20,120),(466,24,155)):
            v = coeffs(n,A,B,tables)
            check_middle(v,None)
            print('smoke',n,min(l*10**12//(m*SCALE) for (l,_),m in zip(v,STD)),
                  'units of 10^-12, elapsed',round(monotonic()-t,2),flush=True)
        print('Smoke only. No band checked.')
        return
    if not argv:
        work = [0,1,2]
    else:
        work = [int(i) for i in argv]
        assert all(0<=i<3 for i in work)
    for ix in work:
        run_band(ix,tables)
    print('All requested bands passed:',work,round(monotonic()-t,2),flush=True)


if __name__=='__main__':
    main(sys.argv[1:])
