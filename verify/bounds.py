"""Small, all-rational bounds used in BOUNDS.md. Requires just Python 3."""
from fractions import Fraction as Q
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Assertions required")


def exp_upper(x):
    # Sum orders 0..15. The remaining tail is dominated by a geometric progression.
    assert 0 <= x < 17
    return (sum(x**i / factorial(i) for i in range(16))
            + x**16 / factorial(16) / (1-x/17))


def theta(j, r, i):
    return 2*i**(2*j)*Q(3,2)**i*r**(i*i)


def bounds():
    a = [4,6,20,120,900,9000,110000,1500000,25000000]
    r = Q(3,5)
    assert theta(8,r,9)*2 < theta(8,r,8)
    for j,cap in enumerate(a):
        u = (j==0)+sum(theta(j,r,i) for i in range(1,8))+2*theta(j,r,8)
        assert u + Q(1,10**110) < cap
    e = (r*r+Q(13,6)*r**3)/(1-r*r) + r**6/(1-r**4)
    assert (1+r*r)*exp_upper(e) + Q(1,10**110) < 6
    w = []
    for j in range(8):
        w.append(a[j+1]*a[0]**j + sum(comb(j,i)*a[i]*w[j-i]*a[0]**(i-1)
                                      for i in range(1,j+1)))
    P = [10**i for i in (8,9,10,11,12,14)]
    for j in range(6):
        v = (a[0]**(7-j)*w[j],
             a[0]**(6-j)*(w[j+1]+8*6*w[j]),
             a[0]**(5-j)*(w[j+2]+16*6*w[j+1]+(8*6*a[0]+56*36)*w[j]))
        assert max(v)+1 < P[j]
    p = (1+r)**2
    g = h = 1+r*r
    l = 24*h + 40*g
    v = 80*r*r + 400*g*g + 20*24*g*h + 155*h*h
    assert max(v*p*p + 8*h*h*(g+l)*p + 72*h**4, h*l*p*p + 16*h**3*p, h*h*p*p) < 10**5
    assert 10**5 * 43 * factorial(6) * 24**15 * prod(P) < 10**95

    r = Q(42,100)
    assert 1-Q(13,6)*r+r*r > Q(1,4)
    th = 2*theta(8,r,21)
    assert th < Q(1,10**130)
    qt = 4*(1+r*r)*(th+r**420)
    assert qt < Q(1,10**127)
    assert qt+21*Q(25,24)**20/2**384 < Q(1,10**110)
    assert Q(8,10**110) + 160*Q(25,24)**160/2**384 < Q(1,10**108)

    k, H = 40, 2000
    assert Q(796+k-1,H)+Q(9,50) <= Q(3,5)
    assert exp_upper(Q(1,4)) < Q(4,3)
    assert Q(4,3)*(1+sum(Q(1,2*i) for i in range(1,k))) < 5
    b = Q(7,6)
    s = sum(Q(factorial(k-1)*factorial(k),factorial(k-1-j)*factorial(k+j))
            * (b**j-1) / j for j in range(1,k))
    assert s < 1
    # Additional, weaker margin used only in the first rehearsal.
    loss = sum(Q(factorial(k-1)*factorial(k),factorial(k-1-j)*factorial(k+j))
               * max(0,(2-b**j)*(1-b**(-2)),(b**j-2)*(b*b-1))/j
               for j in range(2,k,2))
    assert s + loss < Q(72,65)
    err = 10**95 * Q(factorial(k),360**k)**2
    assert err < Q(1,10**13)
    assert Q(5,18*10**8)-Q(3,10**12)-err > Q(2,10**9)
    # Band width. Use log(398/233)<.54 and pi>3.1.
    x = Q(54,100)
    assert sum(x**i/factorial(i) for i in range(7)) > Q(398,233)
    assert 32*x*x < Q(31,10)**2
    print("PASS scalar bounds. 10^12 times the interpolation sum, floored:",
          (s * 10**12) // 1)


if __name__ == '__main__':
    bounds()
