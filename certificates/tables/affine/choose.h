// Trial only. CG on the projected quadratic. No float value certifies the bound.
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
using FM=vector<float>;
using FC=complex<float>;
constexpr int idx[]={0,1,4,5};
constexpr int denom=64;
struct basis{FC Q[4][64];};
void choose(const vector<bucket>& B, const IA& A,const vector<C>&pos,const vector<C>&neg,IA&D,string dir){
 vector<basis> Q(n+63);
 for(int u=0;u<n+63;u++)if(B[u].ok)for(int h=0;h<4;h++){
    auto &p=Q[u].Q[h];
    for(int k=8;k<64;k++){auto a=B[u].v[k][idx[h]];p[k]=FC(a.x,a.y);}
    for(int i=0;i<h;i++){
       FC t=0;for(int k=8;k<64;k++)t+=conj(Q[u].Q[i][k])*p[k];
       for(int k=8;k<64;k++)p[k]-=Q[u].Q[i][k]*t;
    }
    double s=0;for(auto z:p)s+=norm(z);assert(s>0);
    for(auto&z:p)z/=sqrt(s);
 }
 auto project=[&](FM& g){
    for(int u=0;u<n+63;u++)if(B[u].ok){
       // For the enlarged space each real input column projects independently.
       for(int j=2*(u%64);j<d;j+=128){
          FC x[2][64],y[2][64]={};
          for(int k=8;k<64;k++)for(int t=0;t<2;t++){
             int a=(u-k)*d+j+t;x[t][k]=FC(g[a],g[a+n*d]);
          }
          for(auto &v:Q[u].Q)for(int t=0;t<2;t++){
             FC z=0;
             for(int k=8;k<64;k++)z+=conj(v[k])*x[t][k];
             for(int k=8;k<64;k++)y[t][k]+=z*v[k];
          }
          for(int k=8;k<64;k++)for(int t=0;t<2;t++){
             int a=(u-k)*d+j+t;g[a]=y[t][k].real();g[a+n*d]=y[t][k].imag();
          }
       }
    }
 };
 FM x(D2),r(D2),y(D2),h(D2);
 for(int i=0;i<D2;i++)h[i]=A[i]*0x1p-30f;
 for(int i=0;i<d;i++)h[i*d+i]+=1.f/denom;
 for(int j=0;j<n;j++)for(int i=0;i<n;i++){
    auto a=pos[j*n+i],b=neg[j*n+i];int u=i*d+2*j,v=u+n*d;
    r[u]=-(a.x+b.x)*0x1p-30f;r[v]=-(a.y+b.y)*0x1p-30f;
    r[u+1]=(a.y-b.y)*0x1p-30f;r[v+1]=-(a.x-b.x)*0x1p-30f;
 }
 project(r);
 auto dd=[](const FM& a,const FM& b){double s=0;for(int i=0;i<D2;i++)s+=double(a[i])*b[i];return s/d;};
 FM p=r;double normr=dd(r,r),gain=0;
 ofstream log(dir+"choose.log");
 for(int step=0;step<16;step++){
    cblas_sgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,d,d,d,1.f,p.data(),d,h.data(),d,0.f,y.data(),d);
    project(y);
    double alpha=normr/dd(y,p);
    for(int i=0;i<D2;i++){x[i]+=alpha*p[i];r[i]-=alpha*y[i];}
    double t=dd(r,r);
    gain+=alpha*normr;
    log<<step+1<<" drop "<<gain<<" residual2 "<<t<<" approx_penalty "<<gain+denom*t<<endl;
    for(int i=0;i<D2;i++)p[i]=r[i]+(t/normr)*p[i];
    normr=t;
    if(denom*t<0.00005)break;
 }
 for(int i=0;i<D2;i++){
    double g=round(x[i]*0x1p24);
    assert(abs(g)<(1<<23));D[i]=I(g);
 }
}
