"""Independent PC-90235 coefficient check, from matrix elements and a series in 2x/(1+2x)."""
from fractions import Fraction as Q
from math import isqrt

one=Q(1)
K=Q(3,16)
pi=Q(314159,100000)
def basis_rows(t,r,w,maxK=8):
    c=(1-t*t)/(1+t*t)
    s=2*t/(1+t*t)
    P=[{0:one},{1:c,-1:s}]+[{j:one} for j in range(2,maxK+2)]
    N=[{-1:c,1:-s}]+[{-j:one} for j in range(2,maxK+2)]
    def D(p): return sum((k+Q(1,4))*v*v for k,v in p.items())
    rows=[[Q(0) for k in range(maxK+1)] for _ in [0,1]]
    for p in P:
        for n in N:
            assert D(p)>0 and D(n)<0
            multiplier=K/D(p)/(-D(n))
            for imag,row in enumerate(rows):
                stencil={}
                for j,a in p.items():
                    for i,b in n.items():
                        k=abs(j-i)
                        stencil[k]=stencil.get(k,0)+a*b*(-1 if imag and j<i else 1)
                assert stencil.get(0,0)==0
                keys=sorted(k for k,v in stencil.items() if v)
                for k in keys:
                    if k>maxK: continue
                    m=one
                    if len(keys)>1:
                        assert len(keys)==2 and keys[-1]-keys[0]==2
                        factor=r if keys[0]==1 else w
                        m+=factor if k==keys[-1] else 1/factor
                    row[k]+=m*multiplier*stencil[k]**2
    return rows
def out(*xs): print(*['%.10f'%x for x in xs])
M=Q('.6853')
for t,lo,hi in [(108,0,31),(65,31,39),(35,39,45),(10,45,50)]:
    pre,pim=basis_rows(Q(t,1000),Q('.85'),Q('1.65'))
    tail=max(max(pre[2:]),max(pim[2:]))
    worst=max(max(u+v/3,v+u/3) for j in [lo,hi] for u,v in [(pre[1]*(1-Q(j,100)),pim[1]*Q(j,100))])
    print('rotation',t,'M - [first, tail]',end=' ')
    out(M-worst,M-tail)
    assert max(worst,tail)<=M
out(pi*pi/(2*M))
p,n=basis_rows(Q(0),Q(0),Q(0))
assert p==n and p[1]==1 and p[2]<=Q('.75') and max(p[3:])<=Q('.48')
print('unrotated',p[1:4])
p,n=basis_rows(Q('.04'),Q('.18'),Q('.18'))
L,U=Q('.864'),Q('1.188')
slacks=[L-p[1],U-n[1],Q('.75')*L-max(p[2],n[2]),Q('.60')*L-max(p[3],n[3]),Q('.48')*L-max(p[4:]+n[4:])]
assert min(slacks)>0
print('gap weights margins',end=' ')
out(*slacks)

def bracket(x):
    n=10**22
    k=isqrt(int(x*n*n))
    return Q(k,n),Q(k+1,n)
def g(x):
    # s = arsinh(sqrt(2x))/sqrt(2x) by atanh(sqrt(t))
    t=2*x/(1+2*x)
    l,h=bracket(1+2*x)
    a=sum(t**j/(2*j+1) for j in range(180))
    s0=a/h
    s1=(a+t**180/(361*(1-t)))/l
    return x-2*x*s1+l-1,1-s1,1-s0,(s0-1/l)/(2*x)
P,A,R,B=map(Q,['.461','.204','.303','.077'])
for row, p, penalty in [('.175 .035 .187 .88 1.2 .1',P,A),('.115 .023 .123 .48 .64 .15',R,B)]:
    a,b,ll,x,y,m=map(Q,row.split())
    g0,l,h,_=g(x)
    _,j,_,k=g(y)
    loss=3*(a*x-g0+(max((a-l)**2,(a-h)**2)+b*b/2)/(2*m))
    # Sylvester's criterion for leading principal minors of even and odd blocks. u0 renormalized.
    w=a-Q('.48')*ll-b/2
    even=(2*a, a-Q('.75')*ll, w)
    odd=(a+b/2-ll, a-Q('.60')*ll, w)
    for (d,e,f),o in [(even,b),(odd,b/2)]:
        assert min(d,d*e-o*o,(d*e-o*o)*f-d*b*b/4,w-b/2)>0
    margins=[j-a-b,k-m,penalty-loss,pi*pi*ll/4-p]
    assert min(margins)>0
    print('tangent margins',end=' ')
    out(*margins)
a,b,d=map(Q,['.981','.427','.917'])
lu,uu=bracket(U)
_,ul=bracket(L)
assert 1/uu>d and (2-ul)/uu>a and ul/(2*lu)<b
assert P>R*b*a
vals=[2*(P/L-A),2*(P-A)+R*d*d-B,2*(P-A)-B+2*P*R*a*a/(2*P+R)]
assert min(vals)>Q('.65')
print('gap floors',end=' ')
out(*vals)
