#define main quick_main
#include "screen.cpp"
#undef main
#include <Accelerate/Accelerate.h>
// Integer projection probes on the 8192 real rows. Values below the exact sum bound.
// Matrix rows here are output coordinates; raw build() uses input-major columns.
int main(int argc,char**argv){
 assert(argc==2);
 init();
 string pre=argv[1];
 auto R=build(pre,false),W=build(pre,true);
 const int step=128;
 vector<double> B((size_t)d*d),A(step*d),C(step*d);
 int64_t mr=0,mw=0;
 for(int i=0;i<d;i++)for(int j=0;j<d;j++){
   auto v=llround(ldexp(R[i][j],67));
   mr=max(mr,int64_t(abs(v)));B[(size_t)i*d+j]=v;
 }
 R.clear();R.shrink_to_fit();
 ofstream csv(pre+"/separation.csv");
 csv<<"row,xx,l1,ref_peak,ref_index\n";
 for(int i=0;i<d;i+=step){
  for(int k=0;k<step;k++)for(int t=0;t<d;t++){
   auto z=llround(ldexp(W[t][i+k],67));
   mw=max(mw,int64_t(abs(z)));A[k*d+t]=z;
  }
  assert(I(mw)*mr*d<(I(1)<<51)&&I(mw)*mw*d<(I(1)<<51));
  cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,step,d,d,1.,A.data(),d,B.data(),d,0.,C.data(),d);
  for(int k=0;k<step;k++){
   int64_t a=0,s=0,top=0;int jtop=0;
   for(int t=0;t<d;t++){
    int64_t z=A[k*d+t];a+=z*z;s+=abs(z);
    double v=abs(C[k*d+t]);assert(v==floor(v));if(v>top)top=int64_t(v),jtop=t;
   }
   int64_t v=0;
   for(int t=0;t<d;t++)v+=int64_t(A[k*d+t])*int64_t(B[(size_t)t*d+jtop]);
   assert(abs(v)==top);
   csv<<i+k<<","<<a<<","<<s<<","<<top<<","<<jtop<<"\n";
  }
 }
 cout<<"rows "<<d<<" maxR "<<mr<<" maxW "<<mw<<" bound "<<(mr*mw*d)<<endl;
}
