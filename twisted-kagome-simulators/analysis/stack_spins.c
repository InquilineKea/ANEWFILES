// periodic Monte Carlo on kagome stacks. args: kind(ising|heis) L Lz stack(abc|aa) J1 J2a J2b J3 Jd Jc0 Jc1 Jc2 Tstart Tend nT sweeps [A] [z|tri]   (heis only: -A (S.e)^2, e along the stack or toward the triangle centre; E=-J s s, energies in units given)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
static uint64_t x=88172645463325252ull;static inline double U(){x^=x<<13;x^=x>>7;x^=x<<17;return (x>>11)*1.1102230246251565e-16;}
int main(int c,char**v){int heis=!strcmp(v[1],"heis"),L=atoi(v[2]),Z=atoi(v[3]),abc=!strcmp(v[4],"abc");double J1=atof(v[5]),J2a=atof(v[6]),J2b=atof(v[7]),J3=atof(v[8]),Jd=atof(v[9]),J0=atof(v[10]),Jc1=atof(v[11]),Jc2=atof(v[12]),T0=atof(v[13]),T1=atof(v[14]);int nT=atoi(v[15]),sw=atoi(v[16]);double An=c>17?atof(v[17]):0;int tri=c>18&&!strcmp(v[18],"tri");double ex[3][3];for(int q=0;q<3;q++){double t=(30+120*q)*M_PI/180;ex[q][0]=tri?cos(t):0;ex[q][1]=tri?sin(t):0;ex[q][2]=!tri;}
 double sx[3]={0,.5,0},sy[3]={0,0,.5}; // fractional
 int N=3*L*L*Z,mx=40;int*nb=malloc(sizeof(int)*N*mx),*nn=calloc(N,sizeof(int));double*JJ=malloc(sizeof(double)*N*mx);
 double al=15.58*M_PI/180;
 #define ID(l,i,j,q) (3*(((l+Z)%Z)*L*L+((i+4*L)%L)*L+((j+4*L)%L))+q)
 for(int l=0;l<Z;l++)for(int i=0;i<L;i++)for(int j=0;j<L;j++)for(int p=0;p<3;p++)for(int dl=-1;dl<=1;dl++)for(int a=-3;a<=3;a++)for(int b=-3;b<=3;b++)for(int q=0;q<3;q++){
  if(Z==1&&dl)continue;double f=a+sx[q]-sx[p],g=b+sy[q]-sy[p];if(abc&&dl){f+=dl/3.;g+=dl/3.;}
  // (abc: layer l+1 shifted by (a1+a2)/3; Z must be a multiple of 3, wrap adds whole vectors)
  double X=f+g/2,Y=g*sqrt(3)/2,r=hypot(X,Y),J=0;int ii=i+a,jj=j+b,ll=l+dl;
  if(abc&&ll==Z){ii+=Z/3;jj+=Z/3;}if(abc&&ll==-1){ii-=Z/3;jj-=Z/3;}
  if(!dl){if(r<1e-6)continue;if(fabs(r-.5)<.01)J=J1;else if(fabs(r-sqrt(3)/2)<.01){
     // twisted kagome: up triangles rotated by al about centres, lattice shrunk by cos al: which of the two gets shorter?
     double cx=.25,cy=sqrt(3)/12,ca=cos(al),sa=sin(al),px=sx[p]+sy[p]/2-cx,py=sy[p]*sqrt(3)/2-cy,qx=sx[q]+sy[q]/2-cx,qy=sy[q]*sqrt(3)/2-cy,ax=a+b/2.,ay=b*sqrt(3)/2;
     double DX=ax*ca+(ca*qx-sa*qy)-(ca*px-sa*py),DY=ay*ca+(sa*qx+ca*qy)-(sa*px+ca*py);J=hypot(DX,DY)/ca<sqrt(3)/2?J2a:J2b;}
   else if(fabs(r-1)<.01){ // p==q; line direction of kagome chains through p?
     double hx=sx[p]+(double)a/2,hy=sy[p]+(double)b/2;hx-=floor(hx+1e-9);hy-=floor(hy+1e-9);int site=0;for(int t=0;t<3;t++)if(fabs(hx-sx[t])<1e-3&&fabs(hy-sy[t])<1e-3)site=1;J=site?J3:Jd;}}
  else{if(r<.01)J=J0;else if(fabs(r-.288675)<.01)J=Jc1;else if(fabs(r-.57735)<.01)J=Jc2;}
  if(tri&&heis&&p!=q)J*=-2;
  if(J!=0){int s=ID(l,i,j,p);if(nn[s]>=mx){puts("too many");return 1;}nb[s*mx+nn[s]]=ID(ll,ii,jj,q);JJ[s*mx+nn[s]++]=J;}}
 for(int s=0;s<N;s++)for(int k=0;k<nn[s];k++){int o=nb[s*mx+k],ok=0;for(int t=0;t<nn[o];t++)if(nb[o*mx+t]==s&&fabs(JJ[o*mx+t]-JJ[s*mx+k])<1e-9)ok=1;if(!ok){puts("asym");return 1;}}
 double*S=malloc(sizeof(double)*3*N);for(int s=0;s<N;s++){S[3*s]=S[3*s+1]=0;S[3*s+2]=heis||J1+Jd>0?1:(U()<.5?-1:1);}
 if(tri)for(int s=0;s<N;s++)for(int q=0;q<3;q++)S[3*s+q]=(s%2?1:-1)*ex[s%3][q];
 printf("# N=%d z=%d\n",N,nn[0]);
 for(int t=0;t<nT;t++){double T=T0+(T1-T0)*t/(nT-1.),E1=0,E2=0,M=0,M2=0,M4=0,Q=0;int cnt=0;
  for(int w=0;w<sw+sw/3;w++){for(int k=0;k<N;k++){int s=(int)(U()*N);double h[3]={0,0,0};for(int q=0;q<nn[s];q++){int o=nb[s*mx+q];double J=JJ[s*mx+q];h[2]+=J*S[3*o+2];if(heis){h[0]+=J*S[3*o];h[1]+=J*S[3*o+1];}}
     if(!heis){double dE=2*S[3*s+2]*h[2];if(dE<=0||U()<exp(-dE/T))S[3*s+2]*=-1;}
     else{double Y[3],*S0=S+3*s,*e=ex[s%3],lin=0;int hb=An==0||U()<.5; // heat bath in the linear field, the axis term by Metropolis
      if(hb){double H=sqrt(h[0]*h[0]+h[1]*h[1]+h[2]*h[2])+1e-12,b=H/T,u=U(),cz=b>1e-9?1+log(u+(1-u)*exp(-2*b))/b:2*u-1,st=sqrt(fmax(0,1-cz*cz)),ph=2*M_PI*U();double n[3]={h[0]/H,h[1]/H,h[2]/H},e1[3],e2[3];double r=hypot(n[0],n[1]);if(r<1e-9){e1[0]=1;e1[1]=e1[2]=0;}else{e1[0]=-n[1]/r;e1[1]=n[0]/r;e1[2]=0;}e2[0]=n[1]*e1[2]-n[2]*e1[1];e2[1]=n[2]*e1[0]-n[0]*e1[2];e2[2]=n[0]*e1[1]-n[1]*e1[0];for(int q=0;q<3;q++)Y[q]=cz*n[q]+st*(cos(ph)*e1[q]+sin(ph)*e2[q]);}
      else if(U()<.5)for(int q=0;q<3;q++)Y[q]=-S0[q];
      else{double sg=sqrt(T/(sqrt(h[0]*h[0]+h[1]*h[1]+h[2]*h[2])+2*fabs(An)+1e-9)),R=0;if(sg>1.5)sg=1.5;for(int q=0;q<3;q++){Y[q]=S0[q]+sg*sqrt(-2*log(U()+1e-300))*cos(2*M_PI*U());R+=Y[q]*Y[q];}R=sqrt(R);for(int q=0;q<3;q++)Y[q]/=R;}
      double u0=0,u1=0;for(int q=0;q<3;q++){u0+=S0[q]*e[q];u1+=Y[q]*e[q];if(!hb)lin-=h[q]*(Y[q]-S0[q]);}
      double dE=lin-An*(u1*u1-u0*u0);if(dE<=0||U()<exp(-dE/T))for(int q=0;q<3;q++)S0[q]=Y[q];}}
   if(w>=sw/3){double m[3]={0,0,0},E=0,ms=0;for(int s=0;s<N;s++){int l=s/(3*L*L);double u=0;for(int q=0;q<3;q++)u+=S[3*s+q]*ex[s%3][q];if(heis)E-=An*u*u;for(int q=0;q<3;q++)m[q]+=(J0<0&&(l&1)?-1:1)*S[3*s+q];for(int q=0;q<nn[s];q++){int o=nb[s*mx+q];E-=.5*JJ[s*mx+q]*(S[3*s]*S[3*o]+S[3*s+1]*S[3*o+1]+S[3*s+2]*S[3*o+2]);}}
     double mm=(m[0]*m[0]+m[1]*m[1]+m[2]*m[2])/N/N;M+=sqrt(mm);M2+=mm;M4+=mm*mm;E1+=E/N;E2+=E/N*E/N;
     if(L%3==0&&(!heis||tri)){double q2=0;for(int p=0;p<3;p++){double cr=0,ci=0;for(int l=0;l<Z;l++)for(int i=0;i<L;i++)for(int j=0;j<L;j++){double ph=2*M_PI*(i-j)/3.;int o=3*ID(l,i,j,p);double sv=heis?S[o]*ex[p][0]+S[o+1]*ex[p][1]+S[o+2]*ex[p][2]:S[o+2];cr+=sv*cos(ph);ci+=sv*sin(ph);}q2+=(cr*cr+ci*ci);}Q+=q2*3/N/N;}cnt++;}}
  printf("T %.4f E %.4f C %.3f m %.4f U4 %.3f Sroot3 %.4f\n",T,E1/cnt,N*(E2/cnt-E1/cnt*E1/cnt)/T/T,M/cnt,1-M4/cnt/(3*M2/cnt*M2/cnt),Q/cnt);fflush(stdout);}
}
