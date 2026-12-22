// Integer-only verification. No floating-point multiply or BLAS in either large product.
#include "axes.cpp"
#include <arm_neon.h>
#include <cmath>
using I=int32_t;
using IA=vector<I>;
using LA=vector<L>;
constexpr int D2=d*d;
IA transpose(const IA& A){
   IA T(D2);
   for(int i=0;i<d;i++)for(int j=0;j<d;j+=32)for(int k=j;k<j+32;k++)T[k*d+i]=A[i*d+k];
   return T;
}
// Compute A B, optionally store exact dyadic H. Accumulate norm exactly.
H multiply(const IA& A,const IA& B,LA* check){
  H total=0;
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
          assert(mag(z)<(H(1)<<48));
          total+=H(z)*z;
       }
    }
  }
  return total;
}
int main(){
  IA Z(D2);
  ifstream f("tmp/Z.bin",ios::binary);f.read((char*)Z.data(),D2*4);assert(f&&f.peek()==EOF);
  for(I x:Z)assert(mag(x)<32768);
  IA T=transpose(Z);
  {
    LA A(D2);
    auto h2=multiply(Z,T,&A);
    ofstream h("tmp/H.bin",ios::binary);vector<double> row(d);
    for(int i=0;i<d;i++){
       for(int j=0;j<d;j++){
          L z=A[i*d+j];assert(mag(z)<(H(1)<<31));row[j]=ldexp(double(z),-30);
       }
       h.write((char*)row.data(),d*8);assert(h);
    }
    cout<<"ZZt=H CHECKED norm2 units 2^-60: "<<dec(h2)<<endl;
    assert(h2<(H(144*144)<<60));
  }
  // R^T in y coordinates. Build U=A_R/sqrt(kappa) from the ideal grid.
  IA rT(D2);
  H base=0;
  {
    ifstream file("tmp/base.bin",ios::binary);
    matrix Rx=make(file,0);file.clear();file.seekg(0);table A;readtab(file,A,0,0);
    for(auto& v:Rx){auto a=ss(v);assert(a<(H(1)<<84));base+=a;}
    for(int l=0;l<64;l++)for(int a=0;a<64;a++){
       int i=64*a+l;
       vector<H> x(d),y(d);
       for(int b=0;b<64;b++){
          int j=64*b+l;
          auto e=A[(b-a+64)%64][i];
          // divide by sqrt(kappa); output denominator 2^32.
          auto unit=[&](L z){
             H t=H(z)*z*(1<<19);
             L lo=0,hi=1LL<<32;
             while(lo+1<hi){L m=(lo+hi)/2;if(H(m)*m*17592165072905LL<=t)lo=m;else hi=m;}
             assert(H(hi)*hi*17592165072905LL>t&&lo<(1LL<<30));
             return z<0?-lo:lo;
          };
          L u=unit(e.a),v=unit(e.b);
          for(int k=0;k<d;k++){
             H r=Rx[2*j][k],s=Rx[2*j+1][k];
             x[k]+=u*r-v*s;y[k]+=v*r+u*s;
          }
       }
       for(int k=0;k<d;k++){
          H p=x[k]>>48,q=y[k]>>48;
          assert(mag(p)<(1<<24)&&mag(q)<(1<<24));
          rT[2*i*d+k]=I(p);rT[(2*i+1)*d+k]=I(q);
       }
    }
  }
  cout<<"Rx centre norm2, divided by d, units 2^-91: "<<dec(base)<<endl;
  // Z^T R_y^T, units 2^(-23-15)
  H total=multiply(T,rT,nullptr);
  cout<<"RZ centre norm2, divided by d, units 2^-89: "<<dec(total)<<endl;
  assert(total*1000<(H(92)<<89)&&base*1000<(H(1676)<<91));
  cout<<"PASS"<<endl;
}
