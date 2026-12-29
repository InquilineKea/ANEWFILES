// Lowest states of Ne fermions with conserved momentum: H = sum e_i n_i + sum_{i<j,k<l} W c+_i c+_j c_l c_k.
// exact_solve in out nev iters upmax [sector ...]   (upmax: at most this many particles in orbitals with band > 0; -1 = no limit)
// in: int32 No Ne Nk | mom[No] band[No] add[Nk*Nk] | double e[No] | per total momentum: complex W[np][np], pairs (i<j) in lexicographic order
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef complex<double> C; typedef uint64_t U;
int main(int argc,char**v){
  ifstream f(v[1],ios::binary);int h[3];f.read((char*)h,12);int No=h[0],Ne=h[1],Nk=h[2];vector<int> mom(No),band(No),add(Nk*Nk);vector<double> e(No);
  f.read((char*)mom.data(),4*No);f.read((char*)band.data(),4*No);f.read((char*)add.data(),4*Nk*Nk);f.read((char*)e.data(),8*No);
  vector<vector<pair<int,int>>> pr(Nk);vector<int> id(No*No,-1);for(int i=0;i<No;i++)for(int j=i+1;j<No;j++){int K=add[mom[i]*Nk+mom[j]];id[i*No+j]=pr[K].size();pr[K].push_back({i,j});}
  vector<vector<C>> W(Nk);for(int K=0;K<Nk;K++){size_t n=pr[K].size();W[K].resize(n*n);f.read((char*)W[K].data(),16*n*n);}if(!f){cerr<<"short input\n";return 1;}
  int nev=atoi(v[3]),M0=atoi(v[4]),up=atoi(v[5]);vector<int> sec;for(int i=6;i<argc;i++)sec.push_back(atoi(v[i]));if(sec.empty())for(int i=0;i<Nk;i++)sec.push_back(i);
  int zero=0;for(int i=0;i<Nk;i++)if(add[i*Nk+i]==i)zero=i;U high=0;for(int i=0;i<No;i++)if(band[i])high|=1ull<<i;
  vector<char> want(Nk,0);for(int K:sec)want[K]=1;vector<vector<U>> B(Nk);
  for(U s=(1ull<<Ne)-1,top=1ull<<No;s<top;){if(up<0||__builtin_popcountll(s&high)<=up){int K=zero;for(U t=s;t;t&=t-1)K=add[K*Nk+mom[__builtin_ctzll(t)]];if(want[K])B[K].push_back(s);}U c=s&-s,r=s+c;s=(((r^s)>>2)/c)|r;}
  ofstream o(v[2],ios::binary);auto par=[](U s,int i){return __builtin_popcountll(s&((1ull<<i)-1))&1;};
  for(int K:sec){auto&b=B[K];size_t n=b.size();vector<vector<pair<uint32_t,C>>> R(n);
    #pragma omp parallel for schedule(dynamic,256)
    for(size_t a=0;a<n;a++){U s=b[a];int oc[64],m=0;for(U t=s;t;t&=t-1)oc[m++]=__builtin_ctzll(t);double dg=0;auto&row=R[a];
      for(int p=0;p<m;p++)dg+=e[oc[p]];
      for(int p=0;p<m;p++)for(int q=p+1;q<m;q++){int i=oc[p],j=oc[q],Q=add[mom[i]*Nk+mom[j]];size_t np=pr[Q].size();U s1=s^(1ull<<i)^(1ull<<j);int g=par(s1,i)^par(s1,j);const C*w=&W[Q][id[i*No+j]*np];
        for(size_t t=0;t<np;t++){int k=pr[Q][t].first,l=pr[Q][t].second;if((s1>>k&1)||(s1>>l&1))continue;if(k==i&&l==j){dg+=w[t].real();continue;}
          U s2=s1|(1ull<<k)|(1ull<<l);if(up>=0&&__builtin_popcountll(s2&high)>up)continue;size_t z=lower_bound(b.begin(),b.end(),s2)-b.begin();row.push_back({(uint32_t)z,(g^par(s1,k)^par(s1,l))?-w[t]:w[t]});}}
      row.push_back({(uint32_t)a,C(dg)});row.shrink_to_fit();}
    int hd[2]={K,(int)n};o.write((char*)hd,8);int ne=min<size_t>(nev,n);
    auto mv=[&](const C*x,C*y){
      #pragma omp parallel for schedule(dynamic,512)
      for(size_t a=0;a<n;a++){double re=0,im=0;for(auto&t:R[a]){const C&z=x[t.first],&w=t.second;re+=w.real()*z.real()-w.imag()*z.imag();im+=w.real()*z.imag()+w.imag()*z.real();}y[a]=C(re,im);}};
    int M=min<size_t>(n,M0);vector<vector<C>> V;vector<double> al,be;mt19937_64 rg(7+K);normal_distribution<double> nd;
    auto ortho=[&](vector<C>&y){for(int rep=0;rep<2;rep++)for(int k=(int)V.size()-1;k>=0;k--){double re=0,im=0;const C*p=V[k].data();
        #pragma omp parallel for reduction(+:re,im)
        for(size_t i=0;i<n;i++){re+=p[i].real()*y[i].real()+p[i].imag()*y[i].imag();im+=p[i].real()*y[i].imag()-p[i].imag()*y[i].real();}
        C c(re,im);
        #pragma omp parallel for
        for(size_t i=0;i<n;i++)y[i]-=c*p[i];}};
    auto nrm=[&](const vector<C>&y){double t=0;for(auto&z:y)t+=norm(z);return sqrt(t);};
    auto fresh=[&](){vector<C> y(n);for(auto&z:y)z=C(nd(rg),nd(rg));ortho(y);double t=nrm(y);for(auto&z:y)z/=t;return y;};
    vector<double> d;vector<vector<double>> Z;                                   // Jacobi-free: implicit QL on the tridiagonal matrix, all vectors
    auto tri=[&](int m){d=vector<double>(al.begin(),al.begin()+m);vector<double> s(m,0);for(int i=0;i+1<m;i++)s[i]=be[i];Z.assign(m,vector<double>(m,0));for(int i=0;i<m;i++)Z[i][i]=1;
      for(int l=0;l<m;l++){for(int it=0;it<300;it++){int q=l;for(;q<m-1;q++){double dd=fabs(d[q])+fabs(d[q+1]);if(fabs(s[q])<=1e-16*dd)break;}if(q==l)break;
          double g=(d[l+1]-d[l])/(2*s[l]),r=hypot(g,1.);g=d[q]-d[l]+s[l]/(g+copysign(r,g));double sn=1,c=1,p=0;int i=q-1;
          for(;i>=l;i--){double ff=sn*s[i],bb=c*s[i];s[i+1]=r=hypot(ff,g);if(r==0){d[i+1]-=p;s[q]=0;break;}sn=ff/r;c=g/r;g=d[i+1]-p;r=(d[i]-g)*sn+2*c*bb;d[i+1]=g+(p=sn*r);g=c*r-bb;
            for(int k=0;k<m;k++){double x=Z[k][i+1];Z[k][i+1]=sn*Z[k][i]+c*x;Z[k][i]=c*Z[k][i]-sn*x;}}
          if(r==0&&i>=l)continue;d[l]-=p;s[l]=g;s[q]=0;}}};
    V.push_back(fresh());vector<C> y(n);vector<int> ix;double res=1e9;int m=0;
    for(m=1;m<=M;m++){mv(V[m-1].data(),y.data());double a=0;for(size_t i=0;i<n;i++)a+=real(conj(V[m-1][i])*y[i]);al.push_back(a);ortho(y);double t=nrm(y);bool brk=t<1e-8;be.push_back(brk?0:t);
      if(m%10==0||m==M){tri(m);ix.resize(m);iota(ix.begin(),ix.end(),0);sort(ix.begin(),ix.end(),[&](int a,int b){return d[a]<d[b];});res=0;for(int j=0;j<min(ne,m);j++)res=max(res,fabs(be[m-1]*Z[m-1][ix[j]]));if(m==M||(m>=ne+5&&res<1e-7))break;}
      if(brk)V.push_back(fresh());else{for(auto&z:y)z/=t;V.push_back(y);}}
    m=min(m,M);o.write((char*)&res,8);for(int j=0;j<nev;j++){double x=j<m&&j<ne?d[ix[j]]:1e9;o.write((char*)&x,8);}
    o.write((char*)b.data(),8*n);for(int j=0;j<nev;j++){vector<C> g(n);if(j<m&&j<ne)for(int k=0;k<m;k++){double z=Z[k][ix[j]];for(size_t i=0;i<n;i++)g[i]+=z*V[k][i];}o.write((char*)g.data(),16*n);}
  }}
