"""Independent diagnostics for the rotated split in PC-90235. These do not prove an infinite-dimensional estimate."""
import numpy as np
from scipy.linalg import toeplitz

def compression(n,t,axis,extra):
    # Euclidean matrix of the weighted cross-block map for real Fourier coefficients.
    # Generate columns directly from cosine/sine Toeplitz bases. Verify that the
    # diagonal upper form dominates the Gram matrix for the truncated block.
    sign=np.arange(-n,n+1)>=0
    I=np.eye(2*n+1)
    c,s=(1-t*t)/(1+t*t),2*t/(1+t*t)
    I[np.ix_([n+1,n-1],[n+1,n-1])]=[[c,-s],[s,c]]
    A=I[:,sign]
    B=I[:,~sign]
    vp=A.T@((np.arange(-n,n+1)+.25)[:,None]*A)
    vn= -B.T@((np.arange(-n,n+1)+.25)[:,None]*B)
    for v in [vp,vn]:assert np.linalg.eigvalsh(v).min()>0 and np.max(abs(v-np.diag(np.diag(v))))<1e-14
    norm=np.sqrt((3/16)/np.outer(np.diag(vp),np.diag(vn)))
    cols=[]
    for j in range(1,2*n+1):
        for z in (1,1j):
            q=np.zeros(2*n+1,complex);q[j]=z
            cols.append((norm*(A.T@toeplitz(q)@B)).ravel())
    cols=np.array(cols)
    m=np.diag(axis+sum(([x,x] for x in extra),[])+[extra[-1]]*(4*n-2-2*len(extra))) - (cols.conj()@cols.T).real
    mineig=np.linalg.eigvalsh(m)[0]
    print('rotation',t,'smallest eigenvalue of majorant minus Gram',mineig)
    assert mineig>0

def potential(a,b,lam,slope,penalty):
    # Truncated modes including k=0. One site can have arbitrary first harmonic phase.
    n=96
    q=np.arange(-n,n+1);w=np.abs(q)
    s=np.choose(np.minimum(w,4),[0,1,.75,.60,.48])
    m=np.eye(len(q))*a+(np.abs(q[None,:]-q[:,None])==2)*(b/2)-lam*np.diag(s)
    # For real controls with the first harmonic real the k=1 sine is absent.
    V=np.eye(len(q));V[:,n-1]+=V[:,n+1];V=np.delete(V,n+1,axis=1)
    vmin=np.linalg.eigvalsh(V.T@m@V)[0]
    u=a+b*np.cos(np.linspace(0,2*np.pi,4096,endpoint=False))
    x=np.full_like(u,1.4)
    for i in range(12):x-=(np.arcsinh(x)-(1-u)*x)/(1/np.sqrt(1+x*x)-1+u)
    f=(u-1)*x*x/2+x*np.arcsinh(x)-np.sqrt(1+x*x)+1
    print('site',a,'minimum eigenvalue',vmin,'slope',np.pi**2*lam/4,'mean penalty',3*f.mean())
    assert vmin>0 and slope<=np.pi**2*lam/4 and 3*f.mean()<penalty

for t,lo,hi in [(.108,0,.31),(.065,.31,.39),(.035,.39,.45),(.010,.45,.50)]:
    # Use the exact leading axes from the elementary Young split, relaxing by 1e-9.
    s=2*t/(1+t*t);c=(1-t*t)/(1+t*t)
    first=[.75*(c+j*s)**2/(.75-2*s*s)+(1+1/.85)*s*s*.1875*(1/((1.25-2*s*s)*1.75)+1/((.75-2*s*s)*2.25))+1e-9 for j in [-1,1]]
    compression(40,t,first,[.6853])
    for y in np.linspace(lo,hi,201):
        x,z=first[0]*(1-y),first[1]*y
        assert max(x+z/3,z+x/3)<.6853
compression(40,.04,[.864,1.188],[.864*.75,.864*.60,.864*.48])
potential(.175,.035,.187,.461,.204)
potential(.115,.023,.123,.303,.077)
