"""Floating/high-precision (NOT rigorous) exploration of the MK flow. mpmath-free: uses python-flint fmpz_poly
fixed point without error tracking. Usage: explore.py lam beta1 beta2 ..."""
import sys, math
from fractions import Fraction
from flint import fmpz_poly, arb, ctx
def init(beta,p,J,grp):
    ctx.prec=p+64
    b=arb(beta); s=(-b).exp()
    I=[(b.bessel_i(arb(m))*s) for m in range(J+3)]
    if grp=='su2': v=[I[j]-I[j+2] for j in range(J+1)]
    else: v=I[:J+1]
    sc=arb(2)**p
    return [int((x*sc).mid().floor().unique_fmpz()) for x in v]
def mul(a,b,p,grp,J):
    def lau(a):
        n=len(a)-1
        w=list(a)
        if grp=='su2':
            for j in range(n-2,-1,-1): w[j]+=w[j+2]
        return w[:0:-1]+w, n
    x,n=lau(a); 
    if a is b: r=(fmpz_poly(x)**2); m=n
    else:
        y,m=lau(b); r=fmpz_poly(x)*fmpz_poly(y)
    c=[int(z) for z in r.coeffs()]; c+= [0]*(2*(n+m)+1-len(c))
    w=c[n+m:]
    if grp=='su2': w=[w[j]-(w[j+2] if j+2<len(w) else 0) for j in range(len(w))]
    w=[z>>p for z in w[:J+1]]
    return w
def flow(beta,lam=4,grp='su2',p=None,J=None,nmax=100000,verbose=0):
    A=(1-1/lam)/3
    if p is None: p=int(9*beta/A*math.log2(lam)/2)+200
    if J is None: J=int(math.sqrt(2*(beta+1)*p*0.7))+20
    a=init(beta,p,J,grp); n=0; one=1<<p; tr=[]
    while True:
        a0=a[0]; a=[(x<<p)//a0 for x in a]
        d1=2 if grp=='su2' else 1
        c1=float(Fraction(a[1],d1*one)); tr.append(c1)
        if 0<c1<1e-9 or n>=nmax: break
        r=None; base=a; e=lam
        while e:
            if e&1: r=base if r is None else mul(r,base,p,grp,J)
            e>>=1
            if e: base=mul(base,base,p,grp,J)
        a0=r[0]; a=[]
        for j,x in enumerate(r):
            d=j+1 if grp=='su2' else 1
            y=(x<<p)//(a0*d); z=(y**lam)>>(p*(lam-1)); a.append(z*d)
        while len(a)>12 and abs(a[-1])<=1: a.pop()
        J=min(J,len(a)+4)
        n+=1
    L=-math.log(c1); Ls=lam*math.log(lam)/(lam-1)
    return n,tr,math.log(L-Ls)-n*math.log(lam)
if __name__=='__main__':
    import time
    lam=int(sys.argv[1]); g=sys.argv[2]
    for b in map(float,sys.argv[3:]):
        t=time.time(); n,tr,ls=flow(b,lam,g); A=(1-1/lam)/3
        print(b,n,'ln sigma=',ls,' +beta lnlam/A:',ls+b*math.log(lam)/A,'%.1fs'%(time.time()-t),flush=True)
