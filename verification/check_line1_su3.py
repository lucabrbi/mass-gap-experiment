"""Independent check. Z(Y)=int_SU3 exp(Re tr UY) = sum_k e^{ik th} * 16*det[s_i^{j} I_{j+k}(s_i)]/Vandermonde(s^2), j=0..2 (U(3) character of det^k)."""
import os,sys,random
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"../lines/1-strong-coupling/src"))
import mpmath as mp, numpy as np
from multiprocessing import Pool
mp.mp.dps=60
def W(Y):
    H=Y*Y.H; e,_=mp.eighe(H); s=[mp.sqrt(abs(x)) for x in e]; th=mp.arg(mp.det(Y))
    I=[[mp.besseli(n,x) for n in range(0,17)] for x in s]
    V=(s[1]**2-s[0]**2)*(s[2]**2-s[0]**2)*(s[2]**2-s[1]**2); Z=mp.mpf(0)
    for k in range(-13,14):
        M=mp.matrix(3,3)
        for i in range(3):
            for j in range(3): M[i,j]=s[i]**j*I[i][abs(j+k)]
        Z+=mp.cos(k*th)*mp.det(M)
    return mp.log(16*Z/V)
def point(a):
    s,th,c2,c3=a; ph=mp.e**(1j*mp.mpf(th)/3); Y0=mp.matrix(3,3)
    for i in range(3): Y0[i,i]=mp.mpf(s[i])*ph
    f=lambda Y: W(Y)-c2*sum(abs(Y[i,j])**2 for i in range(3) for j in range(3))-c3*mp.re(mp.det(Y))
    h=mp.mpf(10)**-10; dirs=[(i,j,u) for i in range(3) for j in range(3) for u in (1,1j)]
    def at(*mv):
        Y=Y0.copy()
        for (i,j,u),c in mv: Y[i,j]+=u*c*h
        return f(Y)
    f0=f(Y0); p=[at((d,1)) for d in dirs]; m=[at((d,-1)) for d in dirs]
    H=np.zeros((18,18)); G=np.zeros((3,3),complex)
    for a_,d in enumerate(dirs):
        G[d[0],d[1]]+=complex(d[2])*float((p[a_]-m[a_])/(2*h)); H[a_,a_]=float((p[a_]+m[a_]-2*f0)/h**2)
        for b in range(a_):
            H[a_,b]=H[b,a_]=float((at((d,1),(dirs[b],1))-p[a_]-p[b]+f0-(at((d,1),(dirs[b],-1))-p[a_]-m[b]+f0))/(2*h**2))
    return max(abs(np.linalg.eigvalsh(H))),np.linalg.norm(G,2),float(f0)
if __name__=="__main__":
    import cover as C
    from fractions import Fraction as Q
    # exact anchor: Y=y*1 by Weyl integration
    def weyl(y,n=60):
        t=np.arange(n)*2*np.pi/n; a,b=np.meshgrid(t,t); e=[np.exp(1j*a),np.exp(1j*b),np.exp(-1j*(a+b))]
        w=abs((e[0]-e[1])*(e[0]-e[2])*(e[1]-e[2]))**2/6; return np.log((w*np.exp(y*(e[0]+e[1]+e[2]).real)).mean())
    Y=mp.diag([mp.mpf('1.3'),mp.mpf('1.3')+mp.mpf(10)**-9,mp.mpf('1.3')-mp.mpf(10)**-9]); print("Weyl anchor",weyl(1.3),mp.nstr(W(Y),14))
    random.seed(7); k2,k3=Q(968,12000),Q(79,2400); pts=[]
    for _ in range(26): pts.append((sorted([random.uniform(.05,1.8) for _ in range(3)],reverse=True),random.uniform(0,np.pi)))
    for th in (0.01,1.0,2.0,3.13): pts+=[([1.8,1.79,1.78],th),([1.8,1.79,.02],th),([1.8,.03,.02],th)]
    with Pool(5) as P: r=P.map(point,[(s,t,mp.mpf(968)/12000,mp.mpf(79)/2400) for s,t in pts])
    s=np.array([p[0] for p in pts]); th=np.array([p[1] for p in pts]); T=C.tails(1.81)
    E=C.evaluate([C.I(s[:,i]) for i in range(3)],C.I(th),C.rat(968,12000),C.rat(79,2400),T)
    r=np.array(r); print("max |hess diff| %.2e grad %.2e; Rem inside enclosure: %s"%(abs(E[0]-r[:,0]).max(),abs(E[1]-r[:,1]).max(),bool(((E[2].l<=r[:,2]+1e-12)&(r[:,2]<=E[2].h+1e-12)).all())))
    print("one-sided: evaluate>=mine-1e-9:",bool((E[0]>=r[:,0]-1e-9).all()),bool((E[1]>=r[:,1]-1e-9).all()))
    # dense scan of the proved sup bounds
    g=np.linspace(0,1.8,31); t=np.linspace(0,np.pi,41); B=np.array([(a,b,c,u) for a in g for b in g if b<=a for c in g if c<=b for u in t])
    X=C.evaluate([C.I(B[:,i]) for i in range(3)],C.I(np.minimum(B[:,3],3.14159265358)),C.rat(968,12000),C.rat(79,2400),T)
    print("scan rem: hess %.5f<=.0745 grad %.5f<=.0165 range [%.5f,%.5f] in [-.0004,.0238]"%(X[0].max(),X[1].max(),X[2].l.min(),X[2].h.max()))
    g=g/1.8*.5957; B[:,:3]*=.5957/1.8; X=C.evaluate([C.I(B[:,i]) for i in range(3)],C.I(np.minimum(B[:,3],3.14159265358)),(0,0),(0,0),T); print("scan var: %.5f<=.2175"%X[0].max())
    # independent Lambda and alpha
    n=24; irr=[(p,q) for p in range(n) for q in range(n) if 0<p+q<n]; ix={x:i for i,x in enumerate(irr)}; tt=.3;c2=.968/12;c3=.79/24
    a=6*(10*c2*tt**2+30*c3*tt**3); J=np.diag([2/3*(p*p+q*q+p*q+3*p+3*q) for p,q in irr])
    for (p,q),i in ix.items():
        for x in ((p+1,q),(p-1,q+1),(p,q-1)):
            if x in ix: J[i,ix[x]]-=2*a/3; J[ix[x],i]-=2*a/3
    L=np.linalg.eigvalsh(J)[0]; Sg=10*(2*c2*tt**2+9.66*c3*tt**3)+10*c2*tt**2+30*c3*tt**3
    print("a %.4f Lambda %.5f alpha %.5f"%(a,L,6*np.exp(6*.0242)*(Sg*np.sqrt(.2175/L)+(11*tt**2*.0745+tt*.0165)/L)))
