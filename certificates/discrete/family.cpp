#define main screen_main
#include "screen.cpp"
#undef main
#include <numeric>
// A single periodic input against every table choice. Independent k contributions at one output.
int main(){
 init();
 string base="iterations/34",out="iterations/35";
 string choices[8]={"iterations/33",base,out+"/s2048",out+"/s4096",out+"/s6144",out+"/s8192",out+"/s10240",out+"/s12288"};
 auto R=build(base,false);auto A=decode(base,true,0);
 constexpr int width=16;
 using record=array<int,d>;
 using T=int64_t;
 using weights=array<T,8>;
 static record w[8][width];
 for(int h=0;h<8;h++){
  auto B=decode(choices[h],true,1);
  for(int ii=0;ii<width;ii++)for(int jj=0;jj<d;jj++){
    int row=ii*512,r=row%n,j=jj/2,k=(j-r)&63;
    Z p,q;
    for(int s=0;s<4;s++){
     int u=r+n*s,b=(u+k)%S;
     Z v=B[k][u]*A[((j-b)&(n-1))/64][b];
     if(s&1)q=q+v;else p=p+v;
    }
    int e=(-4LL*(rev6[r/64]+64*rev6[r%64])*pw[j])&65535;
    p=p-tw[e]*Z{I(17592165072905LL)<<43,0};
    I t=row<n? (jj%2?-p.y+q.x:p.x+q.y):(jj%2?p.x-q.y:p.y+q.x);
    w[h][ii][jj]=llround(ldexp(double(t),-37));
  }
 }
 for(auto& r:R)for(auto& e:r)e=llround(ldexp(e,67));
 double best=0;
 for(int ii=0;ii<width;ii++){
  record z{},x{};
  int maxval=0;for(int t=0;t<d;t++){for(int h=0;h<8;h++)z[t]+=w[h][ii][t];maxval=max(maxval,abs(z[t]));}
  V xx(d);T l=0;
  array<weights,64> a{};
  for(int t=0;t<d;t++){
   int k=(t/2)&63;
   x[t]=lround(z[t]*1024./maxval);xx[t]=x[t];l+=abs(x[t]);
   for(int h=0;h<8;h++)a[k][h]+=T(x[t])*w[h][ii][t];
  }
  T mn=0;for(int k=0;k<64;k++)mn+=*min_element(a[k].begin(),a[k].end());
  V ref=mul(R,xx);T mx=llround(peak(ref));
  double ratio=double(mn-l)/(mx+l);
  cout<<"row "<<ii*512<<" numerator "<<mn<<" baseline "<<mx<<" l1 "<<l<<" bound "<<setprecision(12)<<ratio<<"\n";
  if(ratio>best){
   best=ratio;
   ofstream input(out+"/family-input.txt"), contrib(out+"/family-by-k.csv"),rfile(out+"/family-reference.csv");
   contrib<<"k";for(int h=0;h<8;h++)contrib<<",h"<<h;contrib<<"\n";
   for(int t=0;t<d;t++){input<<t<<" "<<x[t]<<"\n";rfile<<t<<","<<llround(ref[t])<<"\n";}
   for(int k=0;k<64;k++){contrib<<k;for(auto v:a[k])contrib<<","<<v;contrib<<"\n";}
   ofstream hdr(out+"/family-witness.txt");hdr<<ii*512<<" "<<mn<<" "<<mx<<" "<<l<<"\n";
  }
 }
}
