#include <array>
#include <vector>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <functional>
#include <algorithm>
#include <string>
using namespace std;
using I=__int128_t;using U=__uint128_t;
constexpr int n=4096,d=2*n,S=4*n;
constexpr I H=I(1)<<52, unit=H*H;
struct Z{I x=0,y=0;};
Z operator+(Z a,Z b){return {a.x+b.x,a.y+b.y};}
Z operator-(Z a,Z b){return {a.x-b.x,a.y-b.y};}
inline I prod(I a,I b){
 // floor(a*b/2^104), with signed high halves and unsigned low halves
 I ah=a>>52,bh=b>>52,al=a&(H-1),bl=b&(H-1);
 return ah*bh+((al*bh+bl*ah+((al*bl)>>52))>>52);
}
inline Z operator*(Z a,Z b){return {prod(a.x,b.x)-prod(a.y,b.y),prod(a.y,b.x)+prod(a.x,b.y)};}
Z tw[65536];int pw[S],rev6[64];
I asint(string s){I v=0;for(char c:s)v=10*v+c-'0';return v;}
Z fac[2]={{asint("20282409599224447343623701135150"),0},{asint("20282409601880778489426126569459"),0}};
void init(){
 ifstream f("tmp/twiddle.bin",ios::binary);f.read((char*)tw,sizeof tw);assert(f&&tw[0].x==unit&&tw[S].y==unit);
 pw[0]=1;for(int j=1;j<S;j++)pw[j]=pw[j-1]*5%65536;
 for(int j=0;j<64;j++)for(int b=0;b<6;b++)rev6[j]|=((j>>b)&1)<<(5-b);
}
using Tab=vector<vector<Z>>;
Tab decode(const string& pre,bool w,int l){
 int N=w?S:n<<l, num=l&&!w?127:64;
 ifstream f(pre+(w?"/W":"/R")+to_string(l)+".bin",ios::binary);assert(f);
 Tab tab(num,vector<Z>(N));
 vector<int64_t> raw(2*N);
 for(int t=0;t<num;t++){
  int64_t k;f.read((char*)&k,8);f.read((char*)raw.data(),16*N);
  assert(f&&k==(l?(t<64?t:t+n-127):64*t));
  vector<Z>a(N);
  I total=0;
  for(int j=0,idx=0;j<N;j++){
   if(j){int step=N>>1;while(idx&step){idx^=step;step>>=1;} idx|=step;}
   assert(abs(raw[j])<(1LL<<49)&&abs(raw[j+N])<(1LL<<49));
   total+=abs(raw[j])+abs(raw[j+N]);
   a[idx]=Z{H*raw[j],H*raw[j+N]}*tw[j*(S/N)];
  }
  assert(total<(I(1)<<58));
  for(int m=1;m<N;m*=2)for(int i=0;i<N;i+=2*m)for(int j=0;j<m;j++){
   Z u=a[i+j],v=a[i+j+m]*tw[j*(32768/m)];a[i+j]=u+v;a[i+j+m]=u-v;
  }
  for(int r=0;r<N;r++){
   Z x=a[(pw[r]>>2)%N]*fac[l];
   assert(x.x<unit/16&&x.x>-unit/16&&x.y<unit/16&&x.y>-unit/16);
   tab[t][r]=x;
  }
 }
 assert(f.peek()==EOF);return tab;
}
using V=vector<double>;
using Matrix=vector<V>;
Matrix build(string pre,bool w,string bpath=""){
 auto A=decode(pre,w,0),B=decode(bpath.empty()?pre:bpath,w,1);
 Matrix M(d,V(d));
 for(int j=0;j<n;j++){
  V &x=M[2*j],&y=M[2*j+1];
  for(int r=0;r<n;r++){
   int k=(j-r)&63;
   Z p,q;
   if(w){
    for(int s=0;s<4;s++){
     int u=r+n*s,b=(u+k)%S;
     Z v=B[k][u]*A[((j-b)&(n-1))/64][b];
     if(s&1)q=q+v;else p=p+v;
    }
   }else{
    for(int s=0;s<2;s++){
     int u=r+n*s,b=(u+k)%n;
     Z v=B[k][u]*A[((j-b)&(n-1))/64][b];
     if(k){
      b=(b+n-64)%n; v=v+B[k+63][u]*A[((j-b)&(n-1))/64][b];
     }
     if(s&1)q=q+v;else p=p+v;
    }
   }
   int e=(-4LL*(rev6[r/64]+64*rev6[r%64])*pw[j])&65535;
   p=p-tw[e]*Z{I(17592165072905LL)<<43,0};
   x[r]=ldexp(double(p.x+q.y),-104); x[r+n]=ldexp(double(p.y+q.x),-104);
   y[r]=ldexp(double(-p.y+q.x),-104); y[r+n]=ldexp(double(p.x-q.y),-104);
  }
 }
 return M;
}
double dot(const V &x,const V &y){
 double s=0;for(int i=0;i<d;i++)s+=x[i]*y[i];return s;
}
double norm(const V& x){return sqrt(dot(x,x));}
double peak(const V& x){double a=0;for(double t:x)a=max(a,abs(t));return a;}
V mul(const Matrix& m,const V& x){
 V y(d);for(int j=0;j<d;j++)if(x[j])for(int i=0;i<d;i++)y[i]+=x[j]*m[j][i];return y;
}
void assess(const Matrix& R,const Matrix& W,const string& pre){
 cout<<setprecision(13);
 double a=0,b=0,mp=0,mr=0;int pi=-1,ri=-1,np=0,nr=0;
 ofstream out(pre+"/axes.csv");out<<"index,rnorm,wnorm,rpeak,wpeak\n"<<setprecision(15);
 for(int i=0;i<d;i++){
  double x=norm(R[i]),y=norm(W[i]),p=peak(R[i]),q=peak(W[i]);a+=x*x;b+=y*y;
  if(q/p>mp)mp=q/p,pi=i;if(y/x>mr)mr=y/x,ri=i;
  np+=q>p;nr+=y>x;out<<i<<","<<x<<","<<y<<","<<p<<","<<q<<"\n";
 }
 cout<<"Frob "<<sqrt(b/a)<<" worstRMSE "<<mr<<" axis "<<ri<<" degraded "<<nr<<" worstPeak "<<mp<<" axis "<<pi<<" degraded "<<np<<endl;
 for(auto name:{"27","29","29-rev","30-rev"}){
  ifstream f(string("data/")+name+".txt");assert(f);
  int i;double v;V x(d);while(f>>i>>v){assert(i>=0&&i<d);x[i]=v;}
  V u=mul(R,x),w=mul(W,x);cout<<"old "<<name<<" RMSE "<<norm(w)/norm(u)<<" peak "<<peak(w)/peak(u)<<"\n";
 }
 // Challenge the peak condition with a fixed row, all 8192 real inputs at once.
 for(int i:{0,3710,7999}){
  V x(d);for(int j=0;j<d;j++)x[j]=W[j][i]>=0?1:-1;
  auto r=mul(R,x),w=mul(W,x);
  cout<<"sign "<<i<<" R "<<peak(r)<<" W "<<peak(w)<<" RMSE "<<norm(w)/norm(r)<<" peak "<<peak(w)/peak(r)<<endl;
 }
}
int main(int argc,char**argv){
 assert(argc==2);init();string pre=argv[1];
 auto R=build(pre,false);auto W=build(pre,true);assess(R,W,pre);return 0;
}
