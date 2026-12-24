"""Independent check of line 4: MK flow of 4D SU(2), b=2, by high-precision quadrature. Prints ln sigma against the certified value."""
import mpmath as mp
mp.mp.dps=40
def run(beta,N=None,J=None):
    beta=mp.mpf(beta); J=J or int(14*mp.sqrt(beta)+45); N=N or 4*J+8
    th=[mp.pi*k/N for k in range(1,N)]
    s=[[mp.sin((j)*t) for t in th] for j in range(1,J+1)]
    sn=s[0]
    # class function f, Haar 2/pi sin^2; chi_d=sin(d t)/sin t ; trapezoid is exact for band-limited
    def coeff(f):
        g=[a*b for a,b in zip(f,sn)]
        a=[mp.fdot(g,row)*2/N for row in s]
        return [a[d]/(d+1)/a[0] for d in range(J)]
    f=[mp.e**(beta*(mp.cos(t)-1)) for t in th]
    c=coeff(f); n=0
    while c[1]>mp.mpf('1e-9'):
        f=[mp.fdot([(d+1)*c[d] for d in range(J)],[s[d][k] for d in range(J)])/sn[k] for k in range(N-1)]
        m=max(f); f=[(x/m)**4 for x in f]
        c=[x**4 for x in coeff(f)]; n+=1
        if n>200: break
    return n, mp.log((-mp.log(c[1])-mp.mpf(4)/3*mp.log(4))/mp.mpf(4)**n)
for b,ref in (("1","-3.180408355485"),("2.3","-10.022640107021"),("10","-52.154062211684")):
    n,v=run(b); print(b,n,mp.nstr(v,15),ref,"diff",mp.nstr(v-mp.mpf(ref),3),flush=True)
