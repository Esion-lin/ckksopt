// Read bound.py fixed-point public tables. Fixed-point formation only. Selection uses other translation units.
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
struct wideVal{H x=0,y=0;};
using table=array<vector<z>,128>;
using Vec=array<L,d>;
struct Gram{H a,b,c;};
using matrix=vector<Vec>;
H dot(const Vec& x,const Vec& y){
 H a=0;for(int i=0;i<d;i++)a+=H(x[i])*y[i];
 return a;
}
H ss(const Vec& x){return dot(x,x);}
wideVal product(const z& v,const z& w){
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
L Kx[64][64],Ky[64][64];
void setK(const table& B){
 for(int l=0;l<64;l++)for(int c=0;c<64;c++){
   auto q=B[(l-c+64)%64][c+(c>l?d:0)];
   Kx[l][c]=q.a>>8;Ky[l][c]=q.b>>8;
   assert(mag(Kx[l][c])<(1LL<<34)&&mag(Ky[l][c])<(1LL<<34));
 }
}

matrix make(ifstream& f,int w){
 table A,B;
 readtab(f,A,0,w);readtab(f,B,1,w);
 matrix M(d);if(w)setK(B);
 for(int j=0;j<n;j++){
   auto& x=M[2*j];auto& y=M[2*j+1];
   for(int r=0;r<n;r++){
     wideVal p,q;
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
