/* 4D (or lower-D) lattice gauge theory, G = SU(2) or U(1), action
 *   S = beta * sum_p s_p,   s_p = 1 - Re tr U_p / 2
 * (U(1) is embedded as diag(e^{i t}, e^{-i t}), so s_p = 1 - cos theta_p.)
 * Links are unit quaternions a0 + i a.sigma stored as float4 {a0,a1,a2,a3}.
 *
 * Boundary modes: "periodic", or a box of N[mu] cells whose surface links are
 * frozen to a chosen configuration.  A direction with N=0 is absent, which
 * gives 2D/3D theories for exact tests.  See usage() for options.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef float q4 __attribute__((ext_vector_type(4)));

/* ---------- RNG: xoshiro256+ seeded by splitmix64 ---------- */
static uint64_t rs[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t rnext(void){uint64_t r=rs[0]+rs[3],t=rs[1]<<17;rs[2]^=rs[0];rs[3]^=rs[1];rs[1]^=rs[2];rs[0]^=rs[3];rs[2]^=t;rs[3]=rotl(rs[3],45);return r;}
static inline double rnd(void){return ((rnext()>>11)+0.5)*0x1.0p-53;} /* in (0,1) */
static void rseed(uint64_t s){for(int i=0;i<4;i++){uint64_t z=(s+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;rs[i]=z^(z>>31);}}

/* ---------- quaternions: (a0 + i a.s)(b0 + i b.s) = a0b0 - a.b + i(a0 b + b0 a - a x b).s ---------- */
static inline q4 mul(q4 a,q4 b){
  q4 r=a.xxxx*b;
  r+=a.yyyy*(q4){-1,1,1,-1}*b.yxwz;
  r+=a.zzzz*(q4){-1,-1,1,1}*b.zwxy;
  r+=a.wwww*(q4){-1,1,-1,1}*b.wzyx;
  return r;}
static inline q4 dag(q4 a){return a*(q4){1,-1,-1,-1};}
static inline float nrm2(q4 a){q4 b=a*a;return b.x+b.y+b.z+b.w;}

static int N[4],ext[4],act[4],V,periodic=0,u1=0,metro=0;
static int *nb[4],*nbm[4];             /* neighbour site tables, -1 outside */
static q4 *U;                          /* U[4*x+mu] */
static uint8_t *live;                  /* link is updated */
static int *ll,nl;                     /* list of live links */
static double beta;
static void coord(int x,int*c){for(int m=0;m<4;m++){c[m]=x%ext[m];x/=ext[m];}}
static int site(const int*c){return c[0]+ext[0]*(c[1]+ext[1]*(c[2]+ext[2]*c[3]));}

static void setup(void){
  V=1;for(int m=0;m<4;m++){act[m]=N[m]>0;ext[m]=periodic?(act[m]?N[m]:1):N[m]+1;V*=ext[m];}
  U=aligned_alloc(16,sizeof(q4)*4*V);live=calloc(4*V,1);ll=malloc(sizeof(int)*4*V);nl=0;
  for(int m=0;m<4;m++){nb[m]=malloc(4*V);nbm[m]=malloc(4*V);}
  for(int x=0;x<V;x++){int c[4];coord(x,c);
    for(int m=0;m<4;m++){int d[4];memcpy(d,c,16);
      d[m]=c[m]+1;if(d[m]==ext[m])d[m]=periodic?0:-1;nb[m][x]=d[m]<0?-1:site(d);
      memcpy(d,c,16);d[m]=c[m]-1;if(d[m]<0)d[m]=periodic?ext[m]-1:-1;nbm[m][x]=d[m]<0?-1:site(d);}
    for(int m=0;m<4;m++){if(!act[m])continue;int ok=1;
      if(!periodic){if(c[m]==N[m])ok=0;for(int n=0;n<4;n++)if(n!=m&&act[n]&&(c[n]==0||c[n]==N[n]))ok=0;}
      if(ok){live[4*x+m]=1;ll[nl++]=4*x+m;}}}
}
static q4 haar(void){
  if(u1){double t=2*M_PI*rnd();return (q4){cosf(t),0,0,sinf(t)};}
  for(;;){double a[4],s=0;for(int i=0;i<4;i++){a[i]=2*rnd()-1;s+=a[i]*a[i];}
    if(s<1&&s>1e-4){s=1/sqrt(s);return (q4){a[0]*s,a[1]*s,a[2]*s,a[3]*s};}}
}
static inline q4 staple(int x,int m){
  q4 A=0;int xm=nb[m][x];
  for(int n=0;n<4;n++){if(n==m||!act[n])continue;
    int xn=nb[n][x],xb=nbm[n][x],xmb=nbm[n][xm];
    A+=mul(U[4*xm+n],dag(mul(U[4*x+n],U[4*xn+m])));
    A+=mul(dag(mul(U[4*xb+m],U[4*xmb+n])),U[4*xb+n]);}
  return A;}
static q4 su2_kp(double a){ /* density ~ sqrt(1-u0^2) exp(a u0) */
  double u0;
  if(a>1.5){for(;;){double c=cos(2*M_PI*rnd());double d=-(log(rnd())+c*c*log(rnd()))/a;double r=rnd();if(r*r<=1-0.5*d){u0=1-d;break;}}}
  else for(;;){double e=exp(-2*a),r=rnd();u0=a<1e-8?2*r-1:1+log(e+r*(1-e))/a;double z=rnd();if(z*z<=1-u0*u0)break;}
  double r=sqrt(fmax(0,1-u0*u0)),ct=2*rnd()-1,st=sqrt(1-ct*ct),ph=2*M_PI*rnd();
  return (q4){u0,r*st*cos(ph),r*st*sin(ph),r*ct};}
static q4 u1_vm(double k){ /* density ~ exp(k cos t): Best-Fisher */
  double t;
  if(k<1e-6)t=2*M_PI*rnd();
  else{double ta=1+sqrt(1+4*k*k),rh=(ta-sqrt(2*ta))/(2*k),r=(1+rh*rh)/(2*rh),f;
    for(;;){double z=cos(M_PI*rnd());f=(1+r*z)/(r+z);double c=k*(r-f),u=rnd();if(c*(2-c)-u>0||log(c/u)+1-c>=0)break;}
    t=acos(fmax(-1,fmin(1,f)));if(rnd()<0.5)t=-t;}
  return (q4){cosf(t),0,0,sinf(t)};}
static void sweep_hb(void){
  for(int i=0;i<nl;i++){int l=ll[i];q4 A=staple(l>>2,l&3);float k=sqrtf(nrm2(A));
    if(metro){ /* independent update used only for cross-checks */
      for(int h=0;h<4;h++){q4 R;double e=0.5;
        if(u1){double t=1.5*(2*rnd()-1);R=(q4){cosf(t),0,0,sinf(t)};}
        else{double a[3],s=1;for(int j=0;j<3;j++){a[j]=e*(2*rnd()-1);s+=a[j]*a[j];}s=1/sqrt(s);R=(q4){s,a[0]*s,a[1]*s,a[2]*s};}
        q4 W=mul(R,U[l]);W/=sqrtf(nrm2(W));double d=mul(W,A).x-mul(U[l],A).x;if(rnd()<exp(beta*d))U[l]=W;}
      continue;}
    q4 u=u1?u1_vm(beta*k):su2_kp(beta*k);
    if(k<1e-6f){U[l]=u;continue;}
    u=mul(u,dag(A/k));U[l]=u/sqrtf(nrm2(u));}
}
static void sweep_or(void){
  if(metro)return;
  for(int i=0;i<nl;i++){int l=ll[i];q4 A=staple(l>>2,l&3);float k2=nrm2(A);if(k2<1e-8f)continue;
    q4 Ad=dag(A);q4 u=mul(mul(Ad,dag(U[l])),Ad);U[l]=u/sqrtf(nrm2(u));}
}
static inline float plaq(int x,int m,int n){ /* Re tr U_p / 2 */
  return mul(mul(U[4*x+m],U[4*nb[m][x]+n]),dag(mul(U[4*x+n],U[4*nb[n][x]+m]))).x;}
static q4 line(int x,int m,int len){q4 r=U[4*x+m];for(int i=1;i<len;i++){x=nb[m][x];r=mul(r,U[4*x+m]);}return r;}
static float wloop(int x,int m,int n,int a,int b){int y=x,z=x;for(int i=0;i<a;i++)y=nb[m][y];for(int i=0;i<b;i++)z=nb[n][z];
  return mul(mul(line(x,m,a),line(y,n,b)),dag(mul(line(x,n,b),line(z,m,a)))).x;}

/* ---------- boundary / start configurations ---------- */
static q4 ph(double t){return (q4){cosf(t),0,0,sinf(t)};}
static q4 bglink(const char*bc,const int*c,int m,double th){
  int h=N[0]/2;
  if(!strcmp(bc,"flux2"))return m==1?ph(th*(c[0]-h)):m==3?ph(th*(c[2]-h)):ph(0);   /* self-dual: planes 01 and 23 */
  if(!strcmp(bc,"flux1"))return m==1?ph(th*(c[0]-h)):ph(0);                        /* plane 01 only */
  if(!strcmp(bc,"vortex"))return (m==0&&c[0]==h&&c[1]>h)?(q4){-1,0,0,0}:ph(0);     /* thin centre vortex through plane 01 */
  if(!strcmp(bc,"frus")){int s=0;for(int j=0;j<m;j++)s+=c[j];return s&1?(q4){-1,0,0,0}:ph(0);} /* every plaquette = -1 */
  if(!strcmp(bc,"haar"))return haar();
  return ph(0);
}
static void fill(const char*bc,double th,int only_frozen){
  for(int x=0;x<V;x++){int c[4];coord(x,c);for(int m=0;m<4;m++)if(!only_frozen||!live[4*x+m])U[4*x+m]=bglink(bc,c,m,th);}}

/* Sokal automatic windowing */
static double tauint(const float*a,int n){double mu=0,v=0;for(int i=0;i<n;i++)mu+=a[i];mu/=n;for(int i=0;i<n;i++)v+=(a[i]-mu)*(a[i]-mu);v/=n;
  if(v<=0)return .5;double t=.5;for(int w=1;w<n/4;w++){double s=0;for(int i=0;i+w<n;i++)s+=(a[i]-mu)*(a[i+w]-mu);t+=s/(n-w)/v;if(w>6*t)break;}return t;}

static int PM[6]={0,0,0,1,1,2},PN[6]={1,2,3,2,3,3};
int main(int ac,char**av){
  int L[4]={4,4,4,4},therm=200,nmeas=1000,nor=3,skip=1,nbin=50,flip=0,start_hot=0,eqn=0,dw=0;uint64_t seed=1;const char*bc="cold";double th=0;beta=2.3;
  for(int i=1;i<ac;i++){
#define A(s) (!strcmp(av[i],s))
    if A("-L"){for(int m=0;m<4;m++)L[m]=atoi(av[i+1]);i++;}
    else if A("-N"){for(int m=0;m<4;m++)L[m]=atoi(av[++i]);}
    else if A("-beta")beta=atof(av[++i]); else if A("-bc")bc=av[++i]; else if A("-theta")th=atof(av[++i]);
    else if A("-therm")therm=atoi(av[++i]); else if A("-meas")nmeas=atoi(av[++i]); else if A("-or")nor=atoi(av[++i]);
    else if A("-skip")skip=atoi(av[++i]); else if A("-bins")nbin=atoi(av[++i]); else if A("-seed")seed=strtoull(av[++i],0,10);
    else if A("-u1")u1=1; else if A("-metro")metro=1; else if A("-hot")start_hot=1; else if A("-flip")flip=1;
    else if A("-eqtherm")eqn=atoi(av[++i]); else if A("-w22")dw=1;
    else{fprintf(stderr,"unknown option %s\n",av[i]);return 2;}}
  rseed(seed);
  if(!strcmp(bc,"equil")){ /* cut the box out of a thermalised periodic lattice with L+2 sites per side */
    periodic=1;for(int m=0;m<4;m++)N[m]=L[m]+2;setup();fill("cold",0,0);if(start_hot)for(int l=0;l<4*V;l++)U[l]=haar();
    for(int i=0;i<eqn;i++){sweep_hb();for(int j=0;j<nor;j++)sweep_or();}
    q4*P=U;int pe[4];memcpy(pe,ext,16);periodic=0;memcpy(N,L,16);setup();
    for(int x=0;x<V;x++){int c[4];coord(x,c);int y=c[0]+pe[0]*(c[1]+pe[1]*(c[2]+pe[2]*c[3]));for(int m=0;m<4;m++)U[4*x+m]=P[4*y+m];}
    if(start_hot)for(int i=0;i<nl;i++)U[ll[i]]=haar();
  }else{
    if(!strcmp(bc,"periodic"))periodic=1;memcpy(N,L,16);setup();fill(bc,th,0);
    if(start_hot)for(int i=0;i<nl;i++)U[ll[i]]=haar();}
  for(int i=0;i<therm;i++){sweep_hb();for(int j=0;j<nor;j++)sweep_or();}

  /* measured plaquette sets, per plane: all live plaquettes; star = 4 touching centre site; cube = inside centre +-1 */
  int np=0;int*px=malloc(sizeof(int)*6*V);uint8_t*pp=malloc(6*V),*pc=malloc(6*V);double nall[6]={0},nst[6]={0},ncu[6]={0};
  for(int x=0;x<V;x++){int c[4];coord(x,c);for(int p=0;p<6;p++){int m=PM[p],n=PN[p];if(!act[m]||!act[n])continue;
      int a=nb[m][x],b=nb[n][x];if(a<0||b<0)continue;if(!(live[4*x+m]||live[4*x+n]||live[4*a+n]||live[4*b+m]))continue;
      int cube=!periodic,star=!periodic;for(int j=0;j<4;j++){if(!act[j])continue;int h=N[j]/2,e=(j==m||j==n);
        if(c[j]<h-1||c[j]+e>h+1)cube=0;if(e?(c[j]!=h&&c[j]!=h-1):c[j]!=h)star=0;}
      px[np]=x;pp[np]=p;pc[np]=cube|(star<<1);np++;nall[p]++;if(cube)ncu[p]++;if(star)nst[p]++;}}
  double nptot=0;for(int p=0;p<6;p++)nptot+=nall[p];
  /* live boundary links: exactly one plaquette with live links contains each */
  int nt=0,*tp=0;if(flip){tp=malloc(sizeof(int)*4*np);for(int i=0;i<np;i++){int x=px[i],m=PM[pp[i]],n=PN[pp[i]];
      int k=!live[4*x+m]+!live[4*x+n]+!live[4*nb[m][x]+n]+!live[4*nb[n][x]+m];for(int j=0;j<k;j++)tp[nt++]=i;}}
  double*fw=0,*fc=0,*fs=0;if(flip){fw=calloc(nt*(size_t)nbin,8);fc=calloc(nt*(size_t)nbin,8);fs=calloc(nt*(size_t)nbin,8);}
  double*bins=calloc(nbin*24,8),*bO=calloc(nbin*2,8);float*sT=malloc(4*nmeas),*sA=malloc(4*nmeas),*cp=malloc(4*np);
  int per=nmeas/nbin;nmeas=per*nbin;int ctr[4];for(int j=0;j<4;j++)ctr[j]=N[j]/2-(act[j]?1:0);
  for(int it=0;it<nmeas;it++){int b=it/per;
    for(int s=0;s<skip;s++){sweep_hb();for(int j=0;j<nor;j++)sweep_or();}
    double al[6]={0},cu[6]={0},st[6]={0};
    for(int i=0;i<np;i++){double s=1-(cp[i]=plaq(px[i],PM[pp[i]],PN[pp[i]]));al[pp[i]]+=s;if(pc[i]&1)cu[pp[i]]+=s;if(pc[i]&2)st[pp[i]]+=s;}
    double S=0,C=0,nc=0;for(int p=0;p<6;p++){S+=al[p];C+=cu[p];nc+=ncu[p];}
    for(int p=0;p<6;p++){double*B=bins+24*b;if(nall[p])B[p]+=al[p]/nall[p]/per;if(ncu[p])B[6+p]+=cu[p]/ncu[p]/per;if(nst[p])B[12+p]+=st[p]/nst[p]/per;
      if(dw&&act[PM[p]]&&act[PN[p]]){int c[4];for(int j=0;j<4;j++)c[j]=(j==PM[p]||j==PN[p])?ctr[j]:N[j]/2;
        if(periodic){double w=0;for(int x=0;x<V;x++)w+=wloop(x,PM[p],PN[p],2,2);B[18+p]+=w/V/per;}else B[18+p]+=wloop(site(c),PM[p],PN[p],2,2)/per;}}
    C=nc?C/nc:0;sT[it]=nc?C:S/nptot;
    double a2=0,o=0;if(nc){a2=(cu[0]/ncu[0]+cu[5]/fmax(ncu[5],1))/2;o=(cu[1]+cu[2]+cu[3]+cu[4])/fmax(1,ncu[1]*4);}sA[it]=a2-o;
    if(flip){bO[2*b]+=C/per;bO[2*b+1]+=S/per;for(int t=0;t<nt;t++){double w=exp(-2*beta*cp[tp[t]]);size_t k=(size_t)b*nt+t;fw[k]+=w/per;fc[k]+=w*C/per;fs[k]+=w*S/per;}}
  }
  printf("{\"group\":\"%s\",\"beta\":%.10g,\"N\":[%d,%d,%d,%d],\"bc\":\"%s\",\"theta\":%.10g,\"seed\":%llu,\"hot\":%d,\"therm\":%d,\"eqtherm\":%d,\"meas\":%d,\"skip\":%d,\"nor\":%d,\"metro\":%d,\"nlive\":%d,\"nplaq\":%.0f,",
    u1?"U1":"SU2",beta,N[0],N[1],N[2],N[3],bc,th,(unsigned long long)seed,start_hot,therm,eqn,nmeas,skip,nor,metro,nl,nptot);
  printf("\"tau_center\":%.4g,\"tau_aniso\":%.4g,",tauint(sT,nmeas),tauint(sA,nmeas));
  const char*nm[4]={"all","cube","star","w22"};
  for(int k=0;k<4;k++){if(k==3&&!dw)continue;printf("\"%s\":[",nm[k]);for(int b=0;b<nbin;b++){printf("%s[",b?",":"");for(int p=0;p<6;p++)printf("%s%.7g",p?",":"",bins[24*b+6*k+p]);printf("]");}printf("],");}
  if(flip){ /* single-boundary-link flips U_t -> -U_t by exact reweighting; signs learnt on even bins, values from odd bins */
    double sum[2][8]={{0}};
    /* jackknife over odd bins; sign from even bins */
    double*W=calloc(nt,8),*X=calloc(nt,8),*Y=calloc(nt,8);double Ob[2]={0};int ne=0;
    for(int b=0;b<nbin;b+=2,ne++){Ob[0]+=bO[2*b];Ob[1]+=bO[2*b+1];for(int t=0;t<nt;t++){size_t k=(size_t)b*nt+t;W[t]+=fw[k];X[t]+=fc[k];Y[t]+=fs[k];}}
    int8_t*sc=malloc(nt),*ss=malloc(nt);for(int t=0;t<nt;t++){sc[t]=X[t]/W[t]>Ob[0]/ne?1:-1;ss[t]=Y[t]/W[t]>Ob[1]/ne?1:-1;}
    memset(W,0,8*nt);memset(X,0,8*nt);memset(Y,0,8*nt);Ob[0]=Ob[1]=0;int no=0;
    for(int b=1;b<nbin;b+=2,no++){Ob[0]+=bO[2*b];Ob[1]+=bO[2*b+1];for(int t=0;t<nt;t++){size_t k=(size_t)b*nt+t;W[t]+=fw[k];X[t]+=fc[k];Y[t]+=fs[k];}}
    double jk[4]={0},j2[4]={0},full[4];
    for(int j=-1;j<nbin;j+=2){double r[4]={0};int n=no-(j>0);double o0=Ob[0],o1=Ob[1];if(j>0){o0-=bO[2*j];o1-=bO[2*j+1];}o0/=n;o1/=n;
      for(int t=0;t<nt;t++){double w=W[t],x=X[t],y=Y[t];if(j>0){size_t k=(size_t)j*nt+t;w-=fw[k];x-=fc[k];y-=fs[k];}
        double dc=x/w-o0,ds=y/w-o1;r[0]+=dc;r[1]+=ds;r[2]+=sc[t]*dc;r[3]+=ss[t]*ds;}
      if(j<0)memcpy(full,r,32);else for(int q=0;q<4;q++){jk[q]+=r[q]/no;j2[q]+=r[q]*r[q]/no;}}
    (void)sum;const char*fn[4]={"signed_center","signed_action","cv_center","cv_action"};
    printf("\"flip\":{\"nt\":%d",nt);for(int q=0;q<4;q++)printf(",\"%s\":[%.6g,%.3g]",fn[q],full[q],sqrt(fmax(0,(no-1)*(j2[q]-jk[q]*jk[q]))));printf("},");
  }
  printf("\"ok\":1}\n");return 0;
}
