// Read bound.py fixed-point public tables. No floating-point operations select the witness.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using L=int64_t;
using H=__int128_t;
constexpr int n=4096, d=8192;
H mag(H t){return t<0?-t:t;}
string dec(H t){
 if(t<0)return "-"+dec(-t);
 return (t>9?dec(t/10):"")+char('0'+t%10);
}
struct z{L a,b,u,v;}; // ideal a+ib in 2^-50, error u+iv in 2^-86
struct wide{H x=0,y=0;};
using table=array<vector<z>,128>;
using Vec=array<L,d>;
struct Gram{H a,b,c;};
using matrix=vector<Vec>;
H dot(const Vec& x,const Vec& y){
 H a=0;for(int i=0;i<d;i++)a+=H(x[i])*y[i];
 return a;
}
H ss(const Vec& x){return dot(x,x);}
wide product(const z& v,const z& w){
 // exact first-order value plus error product, downshifted to 2^-136
 return {H(v.a)*w.u-H(v.b)*w.v+H(w.a)*v.u-H(w.b)*v.v+((H(v.u)*w.u-H(v.v)*w.v)>>36),
 H(v.a)*w.v+H(v.b)*w.u+H(w.a)*v.v+H(w.b)*v.u+((H(v.u)*w.v+H(v.v)*w.u)>>36)};
}
void readtab(ifstream& f,table& m,int i,int w){
 int len=w?4*n:n<<i;
 for(int t=0;t<64+(i&&!w?63:0);t++){
  int k=i?(t<64?t:t+n-127):64*t;
  L tag=-1;f.read((char*)&tag,8);assert(tag==k);
  auto& line=m[i?(k&127):t];
  line.resize(len);
  f.read((char*)line.data(),len*32);assert(f);
  for(auto a:line){
    assert(mag(a.a)<(1LL<<42)&&mag(a.b)<(1LL<<42));
    assert(mag(a.u)<(1LL<<48)&&mag(a.v)<(1LL<<48));
  }
 }
}
L compact(H t){
 t=t>>48;
 assert(mag(t)<(1LL<<46));return L(t);
}
#include "project.inc"
matrix make(ifstream& f,int w){
 table A,B;
 readtab(f,A,0,w);readtab(f,B,1,w);
 matrix M(d);if(w)setK(B);
 for(int j=0;j<n;j++){
   auto& x=M[2*j];auto& y=M[2*j+1];
   for(int r=0;r<n;r++){
     wide p,q;
     int k=(j-r+2*n)%64;
     auto consume=[&](int h,int s){
       int i=r+n*s;int row=(i+h)%(w?4*n:n);
       int v=(j-row+4*n)%n;
       assert(v%64==0);
       auto val=product(B[h%128][i],A[v/64][row]);
       auto& dst=s%2?q:p;
       dst.x+=val.x;dst.y+=val.y;
     };
     if(w){
       for(int s=0;s<4;s++)consume(k,s);
     }else{
       for(int s=0;s<2;s++){consume(k,s);if(k)consume(n+k-64,s);}
     }
     // Complex notation p*x+i*conj(q*x), no common output factor 2.
     x[r]=compact(p.x+q.y);x[r+n]=compact(p.y+q.x);
     y[r]=compact(-p.y+q.x);y[r+n]=compact(p.x-q.y);
   }
 }
 return M;
}
void add(Vec& v,const Vec& a,int sign){
 for(int i=0;i<d;i++)v[i]+=sign*a[i];
}
#include "blocks.inc"
#ifndef COMBINE
int main(){
 static_assert(sizeof(z)==32 && ((H(-1)>>1)==-1));
 ifstream f("tmp/axes.bin",ios::binary);
 matrix R=make(f,0),W=make(f,1);
 blocks(R,W);
 assert(f.peek()==EOF);
 ofstream out("grams.csv");out<<"j,R00,R01,R11,W00,W01,W11\n";
 vector<H> diag(d);
 H sum[2]={0,0};
 for(int j=0;j<n;j++){
   int i=2*j;
   out<<j;int b=0;
   for(const auto* M:{&R,&W}){
     auto a=ss((*M)[i]),c=ss((*M)[i+1]),h=dot((*M)[i],(*M)[i+1]);
     assert(a<(H(1)<<84)&&c<(H(1)<<84));
     diag[i]+=b?a:-a;diag[i+1]+=b?c:-c;
     sum[b++]+=a+c;
     out<<","<<dec(a)<<","<<dec(h)<<","<<dec(c);
   }
   out<<"\n";
 }
 cout<<"squared column sums, denominator 2^176: "<<dec(sum[0])<<" "<<dec(sum[1])<<endl;
 // Greedy signed distinct real axes maximizing W^2 - R^2
 Vec r{},w{};vector<int> used(d);H gap=0;
 ofstream sel("selection.csv");
 sel<<"step,j,isImag,sign,R,W\n";
 for(int t=1;t<=64;t++){
   H best=-(H(1)<<120);
   int got=-1,sign=0;
   for(int i=0;i<d;i++)if(!used[i]){
     H u= t==1?0:dot(w,W[i])-dot(r,R[i]);
     H v=diag[i]+2*mag(u);
     if(v>best){best=v;got=i;sign=u<0?-1:1;}
   }
   assert(got>=0);used[got]=1;
   add(r,R[got],sign);add(w,W[got],sign);
   gap+=best;
   H a=ss(r),b=ss(w);
   assert(gap==b-a);
   sel<<t<<","<<got/2<<","<<got%2<<","<<sign<<","<<dec(a)<<","<<dec(b)<<"\n";
   cout<<t<<" "<<got/2<<" "<<got%2<<" "<<sign<<" ratio squared "<<double(b)/double(a)<<endl;
   if(gap>H(t)*t*(H(1)<<60))break;
 }
}
#endif
