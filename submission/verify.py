"""Finite comparisons for the rotated Fourier test. Standard Python only."""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise SystemExit("Enable Python assertions")

pi0 = F(314159,100000)
def atan_partial(n,k):
    return sum(F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(k))

assert pi0 < 16*atan_partial(5,6)-4*atan_partial(239,3)


def weights(t,r,w):
    c = (1-t*t)/(1+t*t)
    s = 2*t/(1+t*t)
    A = F(5,4)-2*s*s
    B = F(3,4)-2*s*s
    K = F(3,16)
    assert c*c+s*s == 1 and A > B > 0
    def D(k):
        return K*(1/(A*(k+F(3,4)))+1/(B*(k+F(5,4))))
    def first(e):
        return F(3,4)*(c+e*s)**2/B+(1+1/r)*s*s*D(1)
    def tail(k):
        return F(3,4*k-1)+sum(F(3,(4*j+1)*(4*k-4*j-1)) for j in range(2,k-1))
    H2 = tail(2)+K/(A*B)+(1+1/w)*s*s*D(2)
    H3 = tail(3)+(1+r)*c*c*D(1)+(1+1/w)*s*s*D(3)
    H4 = tail(4)+(1+w)*c*c*D(2)+(1+1/w)*s*s*D(4)
    return first(-1),first(1),H2,H3,H4


def up(x):
    return -((-x*10**6)//1)


def gaussian():
    M=F(6853,10000)
    lo=0
    for t,hi in [(108,31),(65,39),(35,45),(10,50)]:
        L,U,h2,h3,h4=weights(F(t,1000),F(17,20),F(33,20))
        for q in [F(lo,100),F(hi,100)]:
            assert max(L*(1-q)+U*q/3,U*q+L*(1-q)/3)<=M
        assert max(h2,h3,h4)<=M
        print("rotation",t,"upper millionths",*[up(x) for x in (L,U,h2,h3,h4)])
        lo=hi
    assert lo==50 and pi0*pi0/(2*M)>F(36,5)


def bounds(y):
    # Enclose sqrt(y) for nonnegative rational y.
    u=10**14
    k=isqrt(y.numerator*u*u//y.denominator)
    return F(k,u),F(k+1,u)


def g_values(x):
    v,V=bounds(2*x)
    r,R=bounds(1+2*x)
    l,h=v/(1+R),V/(1+r)
    assert 0<l<h<1
    def series(t):
        return 2*sum(t**i/i for i in range(1,40,2))
    a=series(l)
    b=series(h)+2*h**41/(41*(1-h*h))
    return (x-V*b+r-1, 1-b/v, 1-a/V, (a-V/r)/V**3)


def site(a,b,lam,x,y,m,slope,intercept):
    A=a-F(48,100)*lam-b/2
    B=a-F(60,100)*lam-b*b/(4*A)
    C=a-F(75,100)*lam-b*b/(4*A)-b*b/(2*a)
    assert A>=b/2 and B>0 and C>=0
    assert a+b/2-lam-b*b/(4*B)>=0
    assert pi0*pi0*lam/4 >= slope
    g,d,D,_=g_values(x)
    _,dy,_,ddy=g_values(y)
    assert x<y and dy>a+b and ddy>=m
    err=max(abs(d-a),abs(D-a))
    penalty=3*(a*x-g+(err*err+b*b/2)/(2*m))
    assert penalty<=intercept
    print("site slope",slope,"penalty upper millionths",up(penalty))


def gap():
    L,U=F(".864"),F("1.188")
    ell=weights(F(".04"),F(".18"),F(".18"))
    assert all(a<=b for a,b in zip(ell,[L,U,L*F(".75"),L*F(".60"),L*F(".48")]))
    print("gap rotation upper millionths",*[up(x) for x in ell])
    P,Q,R,S=map(F,[".461",".204",".303",".077"])
    site(*map(F,[".175",".035",".187",".88","1.2",".10"]),P,Q)
    site(*map(F,[".115",".023",".123",".48",".64",".15"]),R,S)
    target=F(".65")
    assert 2*(P/L-Q)>target
    a,b,d=map(F,[".981",".427",".917"])
    _,l=bounds(L)
    _,u=bounds(U)
    assert d*u<=1 and a*u<=2-l and 4*b*b*U>=L
    assert 2*P-2*Q+R*d*d-S>target
    assert 2*P>=2*R*b*a
    assert 2*P-2*Q-S+2*P*R*a*a/(2*P+R)>target


gaussian()
gap()
print("All comparisons pass. Gaussian lower 36/5. Gap lower 13/20.")
