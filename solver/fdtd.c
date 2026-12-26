// Full-wave (FDTD) simulation of a printed antenna with RF switches.
//   fdtd ring|meander|patch  board_mm  on|off  max_time_ns  out.csv
// Output columns: time (s), source voltage, port voltage. Source resistance is 50 ohm.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#define C0 299792458.0
#define E0 8.8541878e-12
#define M0 (4e-7*M_PI)
#define NP 8
// Switch values from the MACOM MA4AGBLP912 data sheet
#define R_ON 4.0
#define R_OFF 1e4
#define C_OFF 28e-15
#define L_SW 0.5e-9
typedef struct{double x0,x1,y0,y1;}Rect;            // mm
typedef struct{int part,dir;Rect r;}Sheet;          // part 1 = R or C, 2 = L; dir 0 = x, 1 = y
enum{PATCH,RING,MEANDER};
int kind;double H,DX,DY,BX,BY;                      // board thickness, cell size, half board size
Rect port;                                          // x0 = x1: a vertical sheet from ground to top metal
static Rect meander[]={{7,12,-1,1},{6.5,7,-1,7},{5.5,6.5,6.5,7},{5.5,6,-1,-.5},{5.5,6,.5,7},{4.2,5.8,-1,-.5},
  {4.2,4.7,-1,7},{3.1,4.7,6.5,7},{2.9,3.4,.5,7},{1.3,3.5,-1.1,-.5},{1.2,1.7,-1,7},{-.5,1.7,6.4,7},{-.5,0,-1,7},
  {-2.2,0,-1,-.5},{-2.2,-1.7,-1,7},{-4.5,-3.2,6.5,7},{-5,-4.5,-1,7},{7,12,-12,-1.4},{7.4,12,1.4,12}};
#define NM ((int)(sizeof meander/sizeof*meander))
static Sheet ringsw[]={{2,1,{4.2,5.2,-1.8,-1.3}},{1,1,{4.2,5.2,-2.3,-1.8}},{1,1,{10,11.5,1.8,2.3}},{2,1,{10,11.5,1.3,1.8}}};
static Sheet meansw[]={{2,1,{5.5,6,0,.5}},{1,1,{5.5,6,-.5,0}},{2,1,{2.9,3.4,0,.5}},{1,1,{2.9,3.4,-.5,0}},
  {2,0,{-2.7,-2.2,6.5,7}},{1,0,{-3.2,-2.7,6.5,7}}};
Sheet*sw;int nsw;
static void snap(Rect*r){r->x0=round(r->x0/DX)*DX;r->x1=round(r->x1/DX)*DX;r->y0=round(r->y0/DY)*DY;r->y1=round(r->y1/DY)*DY;}
static int in(double v,double a,double b){return v>=a-1e-6&&v<=b+1e-6;}
static int metal(double x,double y){
  if(kind==PATCH) return in(x,-4.5,4.5)&&in(y,-5.98,5.98);
  if(kind==MEANDER){for(int i=0;i<NM;i++)if(in(x,meander[i].x0,meander[i].x1)&&in(y,meander[i].y0,meander[i].y1))return 1;return 0;}
  double r=hypot(x+2.5,y);
  if(r>=2.1&&r<=2.7) return 1;                                                   // inner ring
  if(in(x,22.3,25)&&in(y,-2.86,2.6)) return 1;                                   // pad at the port
  if(in(x,-0.2,22.3)&&in(y,-1.3,1.3)) return 1;                                  // feed line
  if(r>=7&&r<=8.1&&!(x>3.2&&x<6.2&&y>-2.3&&y<4)) return 1;                       // middle ring
  if(in(x,3,4.7)&&in(y,3.9,4.9)) return 1;
  if(r>=12.8&&r<=14.3&&!(x>9.5&&x<12.5&&y>-4.7&&y<2.3)) return 1;                // outer ring
  return 0;}
// axis: fine nodes a..b step d, graded out by L, then PML
static int axis(double*n,double a,double b,double d,double L,double mx){
  double lo[200];int m=0;double s=d,p=0;while(p<L){s=fmin(s*1.3,mx);p+=s;lo[m++]=p;}
  for(int i=0;i<NP;i++){p+=s;lo[m++]=p;}
  int k=0;for(int i=m-1;i>=0;i--)n[k++]=a-lo[i];
  int N=(int)lround((b-a)/d);for(int i=0;i<=N;i++)n[k++]=a+i*(b-a)/N;
  for(int i=0;i<m;i++)n[k++]=b+lo[i];return k;}
int nx,ny,nz;double X[600],Y[600],Z[300];
#define ID(i,j,k) (((size_t)(i)*ny+(j))*nz+(k))
static float*al(size_t n){float*p=aligned_alloc(64,(n*4+63)/64*64);memset(p,0,n*4);return p;}
static void pml(double*x,int n,double dt,float*be,float*ce,float*bh,float*ch){
  for(int i=0;i<n;i++){be[i]=bh[i]=0;ce[i]=ch[i]=0;
   for(int h=0;h<2;h++){double p=h?(i<n-1?.5*(x[i]+x[i+1]):x[i]):x[i],u=0,D;
    if(p<x[NP]){D=x[NP]-x[0];u=(x[NP]-p)/D;}else if(p>x[n-1-NP]){D=x[n-1]-x[n-1-NP];u=(p-x[n-1-NP])/D;}
    if(u<=0)continue;double sm=0.8*4/(377*(x[1]-x[0]));double s=sm*u*u*u,a=0.05*(1-u);
    double b=exp(-(s+a)*dt/E0),c=s/(s+a)*(b-1);if(h){bh[i]=b;ch[i]=c;}else{be[i]=b;ce[i]=c;}}}}
int main(int c,char**v){
  if(c<6){fprintf(stderr,"usage: fdtd ring|meander|patch board_mm on|off max_time_ns out.csv\n");return 1;}
  kind=!strcmp(v[1],"patch")?PATCH:!strcmp(v[1],"meander")?MEANDER:RING;
  DX=.25;DY=.26;BX=25;BY=24.96;port=(Rect){25,25,-2.86,2.6};sw=ringsw;nsw=4;
  if(kind==PATCH){port=(Rect){2,2,-.52,.52};nsw=0;}
  if(kind==MEANDER){DX=DY=1./6;BX=BY=12;port=(Rect){12,12,-1,1};sw=meansw;nsw=6;for(int i=0;i<NM;i++)snap(meander+i);}
  for(int i=0;i<nsw;i++)snap(&sw[i].r);
  H=atof(v[2]);int on=!strcmp(v[3],"on");double tm=atof(v[4])*1e-9;
  nx=axis(X,-BX,BX,DX,8,1.6);ny=axis(Y,-BY,BY,DY,8,1.6);
  nz=axis(Z,0,H,H<1?H/4:(H<2?H/6:H/10),12,1.6);
  double er=2.2,sd=2*M_PI*10e9*E0*er*.0009;
  size_t N=(size_t)nx*ny*nz;
  double dzm=1e9;for(int k=0;k<nz-1;k++)dzm=fmin(dzm,Z[k+1]-Z[k]);
  double dt=.95e-3/(C0*sqrt(1/(DX*DX)+1/(DY*DY)+1/(dzm*dzm)));int nt=tm/dt;
  for(int i=0;i<nx;i++)X[i]*=1e-3;for(int i=0;i<ny;i++)Y[i]*=1e-3;for(int i=0;i<nz;i++)Z[i]*=1e-3;
  float*F[6],*A[3],*B[3];for(int q=0;q<6;q++)F[q]=al(N);for(int q=0;q<3;q++){A[q]=al(N);B[q]=al(N);}
  float *Ex=F[0],*Ey=F[1],*Ez=F[2],*Hx=F[3],*Hy=F[4],*Hz=F[5];
  double *P[3]={X,Y,Z};int n[3]={nx,ny,nz};
  int kg=0,kt=0;for(int k=0;k<nz;k++){if(fabs(Z[k])<1e-9)kg=k;if(fabs(Z[k]-H*1e-3)<1e-9)kt=k;}
  float*iE[3],*iH[3];double*dE[3];
  for(int a=0;a<3;a++){iE[a]=al(n[a]);iH[a]=al(n[a]);dE[a]=calloc(n[a],8);
    for(int i=1;i<n[a]-1;i++){dE[a][i]=.5*(P[a][i+1]-P[a][i-1]);iE[a][i]=1/dE[a][i];}
    for(int i=0;i<n[a]-1;i++)iH[a][i]=1/(P[a][i+1]-P[a][i]);}
  // lumped lists
  typedef struct{size_t id;int t;double g,cx,li,I;double dl,dA;int q;}El;El*L=malloc(sizeof(El)*4000);int nl=0;
  int npy=0,npz=kt-kg;int ip=0;double py0=port.y0*1e-3,py1=port.y1*1e-3,px=port.x0*1e-3;
  for(int i=0;i<nx;i++)if(fabs(X[i]-px)<1e-7)ip=i;
  double Wp=0;
  #define INN(a,l,h) ((a)>=(l)-1e-6&&(a)<=(h)+1e-6)
  for(int j=0;j<ny;j++)if(INN(Y[j],py0,py1))npy++;
  Wp=npy-1;
  for(int i=0;i<nx;i++)for(int j=0;j<ny;j++)for(int k=0;k<nz;k++){size_t id=ID(i,j,k);
    for(int q=0;q<3;q++){int m[3]={i,j,k};if(m[q]>=n[q]-1)continue;int u=(q+1)%3,w=(q+2)%3;
      if(m[u]<1||m[u]>n[u]-2||m[w]<1||m[w]>n[w]-2)continue;
      double e=0,At=0;
      for(int a=0;a<2;a++)for(int b=0;b<2;b++){double ctr[3];double du=P[u][m[u]+a]-P[u][m[u]+a-1],dw=P[w][m[w]+b]-P[w][m[w]+b-1];
        ctr[q]=.5*(P[q][m[q]]+P[q][m[q]+1]);ctr[u]=.5*(P[u][m[u]+a]+P[u][m[u]+a-1]);ctr[w]=.5*(P[w][m[w]+b]+P[w][m[w]+b-1]);
        int s=fabs(ctr[0])<BX*1e-3&&fabs(ctr[1])<BY*1e-3&&ctr[2]>0&&ctr[2]<H*1e-3;e+=du*dw*s;At+=du*dw;}
      double f=e/At,ep=E0*(1+(er-1)*f),sg=sd*f;
      double mid[3]={X[i],Y[j],Z[k]};mid[q]=.5*(P[q][m[q]]+P[q][m[q]+1]);
      int pec=0;if(q<2&&k==kg&&fabs(mid[0])<=(BX+.001)*1e-3&&fabs(mid[1])<=(BY+.001)*1e-3)pec=1;
      if(q<2&&k==kt&&metal(mid[0]*1e3,mid[1]*1e3))pec=1;
      double dl=P[q][m[q]+1]-P[q][m[q]],dA=dE[u][m[u]]*dE[w][m[w]];
      if(!pec&&q==2&&i==ip&&INN(Y[j],py0,py1)&&k>=kg&&k<kt){double wt=(INN(Y[j],py0,py0)||INN(Y[j],py1,py1))?.5:1;
        double R=50*Wp/wt/npz;sg+=dl/(R*dA);L[nl++]=(El){id,0,1/R,wt/Wp,0,0,dl,dA,q};}
      if(!pec&&k==kt)for(int g=0;g<nsw;g++){Sheet*h=sw+g;if(h->dir!=q)continue;
        double x=mid[0]*1e3,y=mid[1]*1e3;Rect r=h->r;if(!in(x,r.x0,r.x1)||!in(y,r.y0,r.y1))continue;
        double t=q?x:y,t0=q?r.x0:r.y0,t1=q?r.x1:r.y1,step=q?DX:DY,len=q?r.y1-r.y0:r.x1-r.x0;
        int cells=(int)lround(len/(q?DY:DX));                       // edges in series
        double fr=((fabs(t-t0)<.01||fabs(t-t1)<.01)?.5:1)*step/(t1-t0); // share of the width
        if(h->part==1){sg+=dl/((on?R_ON:R_OFF)/fr/cells*dA);if(!on)ep+=C_OFF*fr*cells*dl/dA;}
        else L[nl++]=(El){id,1,0,0,dt*dl/(L_SW/fr/cells),0,dl,dA,q};}
      if(pec){A[q][id]=0;B[q][id]=0;}else{double z=sg*dt/2/ep;A[q][id]=(1-z)/(1+z);B[q][id]=dt/ep/(1+z);}
    }}
  int nL=0;for(int l=0;l<nl;l++)nL+=L[l].t;
  fprintf(stderr,"grid %d %d %d steps %d dt %.3g lumped %d inductor edges %d port cols %d\n",nx,ny,nz,nt,dt,nl,nL,npy);
  float*be[3],*ce[3],*bh[3],*ch[3];for(int a=0;a<3;a++){be[a]=al(n[a]);ce[a]=al(n[a]);bh[a]=al(n[a]);ch[a]=al(n[a]);pml(P[a],n[a],dt,be[a],ce[a],bh[a],ch[a]);}
  float*pe[3][2],*ph[3][2];size_t S[3]={(size_t)2*(NP+1)*ny*nz,(size_t)2*(NP+1)*nx*nz,(size_t)2*(NP+1)*nx*ny};
  for(int a=0;a<3;a++)for(int q=0;q<2;q++){pe[a][q]=al(S[a]);ph[a][q]=al(S[a]);}
  int nn=NP+1;float cm=dt/M0;double sig=12e-12,t0=5*sig;
  FILE*fo=fopen(v[5],"w");double pk=0,rec=0;
  for(int t=0;t<nt;t++){
    #pragma omp parallel for schedule(static)
    for(int i=0;i<nx-1;i++)for(int j=0;j<ny-1;j++){size_t o=ID(i,j,0),oy=o+nz,ox=o+(size_t)ny*nz;float ix=iH[0][i]*cm,iy=iH[1][j]*cm;float*iz=iH[2];
      #pragma omp simd
      for(int k=0;k<nz-1;k++){
        Hx[o+k]+=(Ey[o+k+1]-Ey[o+k])*iz[k]*cm-(Ez[oy+k]-Ez[o+k])*iy;
        Hy[o+k]+=(Ez[ox+k]-Ez[o+k])*ix-(Ex[o+k+1]-Ex[o+k])*iz[k]*cm;
        Hz[o+k]+=(Ex[oy+k]-Ex[o+k])*iy-(Ey[ox+k]-Ey[o+k])*ix;}}
    // PML H then E, generic
    for(int ph_=0;ph_<2;ph_++){
      if(ph_==1){
        #pragma omp parallel for schedule(static)
        for(int i=0;i<nx-1;i++)for(int j=0;j<ny-1;j++){size_t o=ID(i,j,0),oy=o-nz,ox=o-(size_t)ny*nz;float ix=iE[0][i],iy=iE[1][j];float*iz=iE[2];
          if(j>0){
          #pragma omp simd
          for(int k=1;k<nz-1;k++)Ex[o+k]=A[0][o+k]*Ex[o+k]+B[0][o+k]*((Hz[o+k]-Hz[oy+k])*iy-(Hy[o+k]-Hy[o+k-1])*iz[k]);}
          if(i>0){
          #pragma omp simd
          for(int k=1;k<nz-1;k++)Ey[o+k]=A[1][o+k]*Ey[o+k]+B[1][o+k]*((Hx[o+k]-Hx[o+k-1])*iz[k]-(Hz[o+k]-Hz[ox+k])*ix);}
          if(i>0&&j>0){
          #pragma omp simd
          for(int k=0;k<nz-1;k++)Ez[o+k]=A[2][o+k]*Ez[o+k]+B[2][o+k]*((Hy[o+k]-Hy[ox+k])*ix-(Hx[o+k]-Hx[oy+k])*iy);}}
      }
      for(int a=0;a<3;a++){int u=(a+1)%3,w=(a+2)%3;
        size_t st[3]={(size_t)ny*nz,nz,1};size_t sa=st[a];
        #pragma omp parallel for schedule(static)
        for(int s=0;s<2*nn;s++){int m=s<nn?s:n[a]-2*nn+s;if(ph_==0&&m>=n[a]-1)continue;if(ph_==1&&(m<1||m>n[a]-2))continue;
          float b=(ph_?be:bh)[a][m],cc=(ph_?ce:ch)[a][m];if(cc==0)continue;float inv=(ph_?iE:iH)[a][m];
          for(int p=0;p<n[u];p++)for(int r=0;r<n[w];r++){size_t id=m*sa+p*st[u]+r*st[w],q=((size_t)s*n[u]+p)*n[w]+r;
            if(ph_==0){ // dHu/dt += dEw/da ; dHw/dt -= dEu/da
              float d1=(F[w][id+sa]-F[w][id])*inv,d2=(F[u][id+sa]-F[u][id])*inv;
              float x1=ph[a][0][q]=b*ph[a][0][q]+cc*d1,x2=ph[a][1][q]=b*ph[a][1][q]+cc*d2;
              F[3+u][id]+=cm*x1;F[3+w][id]-=cm*x2;
            }else{ // dEu/dt -= dHw/da ; dEw/dt += dHu/da
              float d1=(F[3+w][id]-F[3+w][id-sa])*inv,d2=(F[3+u][id]-F[3+u][id-sa])*inv;
              float x1=pe[a][0][q]=b*pe[a][0][q]+cc*d1,x2=pe[a][1][q]=b*pe[a][1][q]+cc*d2;
              F[u][id]-=B[u][id]*x1;F[w][id]+=B[w][id]*x2;}}}}
    }
    double g=((t+.5)*dt-t0)/sig,Vs=exp(-g*g/2),V=0;
    for(int l=0;l<nl;l++){El*e=L+l;float*E=F[e->q];
      if(e->t==0){E[e->id]-=B[e->q][e->id]*(Vs/npz*e->g)/e->dA;V-=E[e->id]*e->dl*e->cx;}
      else{E[e->id]-=B[e->q][e->id]*e->I/e->dA;e->I+=e->li*E[e->id];}}
    double g2=((t+1)*dt-t0)/sig;fprintf(fo,"%.6e,%.6e,%.6e\n",(t+1)*dt,exp(-g2*g2/2),V);
    pk=fmax(pk,fabs(V));rec=fmax(rec*.9985,fabs(V));
    if(t%4000==0){fprintf(stderr,"%d V %.2e env %.2e\n",t,V,rec/pk);fflush(fo);}
    if(!isfinite(V))return 2;if(t>4000&&rec<2e-4*pk)break;}
  fclose(fo);return 0;}
