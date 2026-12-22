// Only public matrices. Each column is a real test on the decoded transform.
#include "axes.cpp"
#include <cmath>
#include <arm_neon.h>
#include <cmath>
using I=int32_t;
using IA=vector<I>;
using LA=vector<L>;
constexpr int D2=d*d;
// Exact integer trial times the weight.
void multiply(const IA& A,const IA& B,LA* check){
  constexpr int strip=8;
  vector<I> tile(d*strip);
  for(int j=0;j<d;j+=strip){
    for(int k=0;k<d;k++)for(int v=0;v<strip;v++)tile[k*strip+v]=B[k*d+j+v];
    for(int i=0;i<d;i+=4){
       int64x2_t t[4][4]={};
       for(int k=0;k<d;k++){
          int32x4_t b0=vld1q_s32(&tile[k*8]),b1=vld1q_s32(&tile[k*8+4]);
          #pragma clang loop unroll(full)
          for(int u=0;u<4;u++){
             I a=A[(i+u)*d+k];
             t[u][0]=vmlal_n_s32(t[u][0],vget_low_s32(b0),a);
             t[u][1]=vmlal_high_n_s32(t[u][1],b0,a);
             t[u][2]=vmlal_n_s32(t[u][2],vget_low_s32(b1),a);
             t[u][3]=vmlal_high_n_s32(t[u][3],b1,a);
          }
       }
       for(int u=0;u<4;u++)for(int v=0;v<4;v++)for(int l=0;l<2;l++){
          L z=t[u][v][l];
          if(check)(*check)[(i+u)*d+j+2*v+l]=z;
          assert(mag(z)<(H(1)<<56));

       }
    }
  }

}

#include <complex>

struct C{L x=0,y=0;};
struct W{H x=0,y=0;};
H sq(C u){return H(u.x)*u.x+H(u.y)*u.y;}
void aj(W& a,C u,C v){a.x+=H(u.x)*v.x+H(u.y)*v.y;a.y+=H(u.x)*v.y-H(u.y)*v.x;}
struct bucket{bool ok=false; C v[64][6];};
struct input{int j;C v;};
#include "choose.h"
int main(int argc,char**argv){
  string dir=argc==2?string(argv[1])+"/":"";
  ifstream v(dir+"tmp/vectors.bin",ios::binary);
  vector<bucket> B(n+63);
  vector<vector<input>> U(n);
  int ng=0;
  for(int u=0;u<n+63;u++){
     int h=v.get();assert(h==1||h==0);if(!h)continue;
     ng++;auto &b=B[u];b.ok=true;
     v.read((char*)b.v,sizeof(b.v));assert(v);
     assert(u>=64&&u<n&&u%64<63);
     for(int k=0;k<64;k++){
       for(auto c:b.v[k])assert(mag(c.x)<(H(1)<<32)&&mag(c.y)<(H(1)<<32));
       for(int i=0;i<2;i++){
         C &a=b.v[k][2+i];a={a.x>>5,a.y>>5};
         U[u-k].push_back({u-64*i,a});
       }
     }
  }
  assert(v.peek()==EOF);
  vector<I> A(d*d);
  {
    ifstream f("tmp/H.bin",ios::binary);
    vector<double> row(d);
    for(int i=0;i<d;i++){
      f.read((char*)row.data(),d*8);assert(f);
      for(int j=0;j<d;j++){
         double a=ldexp(row[j],30);
         assert(a==round(a)&&abs(a)<2147483648.);
         A[i*d+j]=I(a);
      }
    }
    assert(f.peek()==EOF);
  }
  H power=0,u2=0,gg=0,free2=0,unreg=0;
  static_assert(denom==64);
  vector<C> pos(n*n),neg(n*n);
  L peak=0,peak1=0;
  for(int r=0;r<n;r++){
    L x[d]={},y[d]={};
    L l1=0;
    auto &row=U[r];
    assert(row.size()<=128);
    vector<int> seen(n);
    for(auto a:row){
       assert(!seen[a.j]++);
       l1+=abs(a.v.x)+abs(a.v.y);
    }
    peak1=max(l1,peak1);assert(l1<(L(1)<<31));
    for(auto a:row){
       const I *p=&A[2*a.j*d],*q=p+d;
       L s=a.v.x,t=a.v.y;
       assert(mag(s)<(1<<26)&&mag(t)<(1<<26));
       for(int j=0;j<d;j++){
          x[j]+=s*p[j]-t*q[j];y[j]+=t*p[j]+s*q[j];
       }
    }
    for(int j=0;j<n;j++){
       auto& a=pos[j*n+r];auto& b=neg[j*n+r];
       // two coordinates of the same complex output. (x-iy)/2, (x+iy)/2
       a={(x[2*j]+y[2*j+1])>>27,(y[2*j]-x[2*j+1])>>27};
       b={(x[2*j]-y[2*j+1])>>27,(y[2*j]+x[2*j+1])>>27};
    }
    for(auto a:row){
       auto &z=pos[a.j*n+r];
       unreg+=H(z.x)*a.v.x+H(z.y)*a.v.y;
       // U grid 2^-26 to G grid 2^-30, with lambda 2^-6.
       // Fold into the numerator before shifting. No integer division of the scale.
       const int k=2*a.j;
       z.x=(x[k]+y[k+1]+a.v.x*(L(1)<<25))>>27;
       z.y=(y[k]-x[k+1]+a.v.y*(L(1)<<25))>>27;
       power+=H(z.x)*a.v.x+H(z.y)*a.v.y;
       u2+=sq(a.v);
    }
  }
  assert(mag(4*(power-unreg)-u2)<(H(1)<<46));
  cout<<"unreg "<<dec(unreg)<<endl;
  IA D(D2);
  choose(B,A,pos,neg,D,dir);
  // Check row sums and compute D K exactly on the two dyadic grids.
  L peakD=0;
  for(int r=0;r<d;r++){
     L s=0;for(int j=0;j<d;j++)s+=abs(D[r*d+j]);
     peakD=max(peakD,s);assert(s<(1LL<<31));
  }
  LA M(D2);
  multiply(D,A,&M);
  H fee=0;
  for(int r=0;r<n;r++)for(int j=0;j<n;j++){
     int a=r*d+2*j,b=(r+n)*d+2*j;
     for(int l:{a,b,a+1,b+1})fee+=H(D[l])*M[l];
     auto &x=pos[j*n+r],&y=neg[j*n+r];
     x.x+=(M[a]+M[b+1])>>25;x.y+=(M[b]-M[a+1])>>25;
     y.x+=(M[a]-M[b+1])>>25;y.y+=(M[b]+M[a+1])>>25;
  }
  assert(fee>=0);
  ofstream out(dir+"lift.csv");
  // lower triangular blocks of Gram and (inner product vectors)*(...)^*
  int terms=0;
  for(int u=0;u<n+63;u++){
     auto &b=B[u];W P[4][4]={},Q[4][4]={};
     if(b.ok)for(int i=0;i<4;i++)for(int j=0;j<=i;j++)for(int k=0;k<64;k++)
       aj(P[i][j],b.v[k][idx[i]],b.v[k][idx[j]]);
     for(int t=0;t<2;t++){
       for(int j=u%64;j<n;j+=64){
          W w[4]={};
          for(int k=max(0,u-n+1);k<=min(u,63);k++){
             int r=u-k;
             auto g=(t?neg:pos)[j*n+r];
             peak=max(peak,max(abs(g.x),abs(g.y)));assert(peak<(L(1)<<32));
             gg+=sq(g);terms++;
             if(!b.ok||k<8){free2+=sq(g);continue;}
             for(int i=0;i<4;i++)aj(w[i],b.v[k][idx[i]],g);
          }
          if(!b.ok)continue;
          C y[4];for(int i=0;i<4;i++)y[i]={L(w[i].x>>31),L(w[i].y>>31)};
          for(int i=0;i<4;i++)for(int j=0;j<=i;j++)aj(Q[i][j],y[j],y[i]);
       }
     }
     if(b.ok){
       out<<u;
       for(auto tab:{P,Q})for(int i=0;i<4;i++)for(int j=0;j<=i;j++)
          out<<","<<dec(tab[i][j].x)<<","<<dec(tab[i][j].y);
       out<<"\n";
     }
  }
  assert(terms==2*n*n);
  cout<<"ng "<<ng<<"\nl1 "<<peak1<<"\npeak "<<peak<<"\nrowD "<<peakD<<"\nU2 "<<dec(u2)<<"\nP "<<dec(power)<<"\nfee "<<dec(fee)<<"\nG2 "<<dec(gg)<<"\nfree2 "<<dec(free2)<<endl;
}
