#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#include "axes.cpp"
#include <complex>
#include <iomanip>
using C=complex<double>;
using Mat=vector<double>;
void mm(const Mat& a,const Mat& b, Mat& c,double scale=1, bool trans=false,double beta=0){
 cblas_dgemm(CblasRowMajor,CblasNoTrans,trans?CblasTrans:CblasNoTrans,d,d,d,scale,a.data(),d,b.data(),d,beta,c.data(),d);
}
double dotm(const Mat& a,const Mat& b){double v=0;for(size_t i=0;i<a.size();i++)v+=a[i]*b[i];return v/d;}
int main(){
 ifstream f("tmp/axes.bin",ios::binary);
 table A,B;
 Mat R(d*d),H(d*d);
 {
   auto r=make(f,0);readtab(f,A,0,1);readtab(f,B,1,1);
   // R^T in unit y coordinates. y = unitary A x. Normalization 2^49.
   for(int l=0;l<64;l++) {
      double block[128][128];
      for(int a=0;a<64;a++)for(int b=0;b<64;b++){
         int r=a*64+l,k=(b-a+64)%64;
         auto z=A[k][r];
         double re=ldexp(z.a,-50)/sqrt(64*17592165072905./ldexp(1.,61)),im=ldexp(z.b,-50)/sqrt(64*17592165072905./ldexp(1.,61));
         block[2*a][2*b]=block[2*a+1][2*b+1]=re;
         block[2*a][2*b+1]=-im;block[2*a+1][2*b]=im;
      }
      Mat src(128*d),dst(128*d);
      for(int b=0;b<128;b++)for(int i=0;i<d;i++)src[b*d+i]=ldexp(r[128*(b/2)+2*l+(b%2)][i],-39);
      cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,128,d,128,1.,&block[0][0],128,src.data(),d,0.,dst.data(),d);
      for(int b=0;b<128;b++)for(int i=0;i<d;i++)R[(128*(b/2)+2*l+(b%2))*d+i]=dst[b*d+i];
   }
 }
 // T=R^T R
 mm(R,R,H,1,true);
 cout<<setprecision(14)<<"R2 "<<dotm(R,R)<<" R4 "<<dotm(H,H)<<endl;
 Mat T=H;
 // smooth polynomial filter
 int p=12; double step=.175;
 for(double& x:T)x*=-step;
 for(int i=0;i<d;i++)T[i*d+i]+=1;
 Mat Z=T, tmp(d*d);
 for(int i=2;i<=p;i*=2){mm(Z,Z,tmp);Z.swap(tmp);if(i==4)T=Z;}
 mm(Z,T,tmp);Z.swap(tmp);T.clear();T.shrink_to_fit();
 double sc=1/sqrt(dotm(Z,Z)),maxv=0;
 vector<int32_t> coeff(d*d);
 for(int i=0;i<d*d;i++){Z[i]=coeff[i]=round(sc*Z[i]*32768);maxv=max(maxv,abs(Z[i]));}
 assert(maxv<262144);
 ofstream file("tmp/Z.bin",ios::binary);file.write((char*)coeff.data(),d*d*4);file.close();
 mm(Z,Z,tmp,0x1p-30,true);
 cout<<"mean "<<ldexp(dotm(Z,Z),-30)<<" RZ2 "<<dotm(H,tmp)<<" H2 "<<dotm(tmp,tmp)<<" peak "<<maxv<<endl;
 ofstream h("tmp/H.bin",ios::binary);h.write((char*)tmp.data(),d*d*8);
}
