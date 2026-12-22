#define main quick_main
#include "screen.cpp"
#undef main
#include <numeric>
#include <map>
// Find one fixed x which defeats all B choices. Only k=38 is read in the monitored output rows.
int main(){
 init();
 string base="iterations/34",out="iterations/35";
 string choices[8]={"iterations/33",base,out+"/s2048",out+"/s4096",out+"/s6144",out+"/s8192",out+"/s10240",out+"/s12288"};
 auto R=build(base,false);
 const int k=38;
 using row=array<int,128>;
 static row w[8][128];
 for(int h=0;h<8;h++){
  auto A=decode(base,true,0),B=decode(choices[h],true,1);
  for(int ii=0;ii<128;ii++)for(int jj=0;jj<128;jj++){
    int r=ii*64%n,j=(jj/2)*64+k;
    Z p,q;
    for(int s=0;s<4;s++){
     int u=r+n*s,b=(u+k)%S;
     Z v=B[k][u]*A[((j-b)&(n-1))/64][b];
     if(s&1)q=q+v;else p=p+v;
    }
    int e=(-4LL*(rev6[r/64]+64*rev6[r%64])*pw[j])&65535;
    p=p-tw[e]*Z{I(17592165072905LL)<<43,0};
    I t=ii<64? (jj%2?-p.y+q.x:p.x+q.y):(jj%2?p.x-q.y:p.y+q.x);
    w[h][ii][jj]=llround(ldexp(double(t),-37));
  }
 }
 using T=int64_t;
 vector<array<int,128>> rmat(d);
 for(int i=0;i<d;i++)for(int j=0;j<128;j++)rmat[i][j]=llround(ldexp(R[j/2*128+2*k+j%2][i],67));
 struct sol{double ratio=0;int i,imax;T denom,l1;row x;array<T,8> vals;};
 map<int,sol> best;
 for(int i=0;i<128;i++){
  row z{},ord{};
  for(int j=0;j<128;j++){for(int h=0;h<8;h++)z[j]+=w[h][i][j];ord[j]=j;}
  sort(ord.begin(),ord.end(),[&](int a,int b){return abs(z[a])>abs(z[b]);});
  for(int num:{1,2,3,4,6,8,12,16,24,32,48,64,96,128}){
   row x{};T l=0;
   for(int t=0;t<num;t++){
    int j=ord[t];x[j]=lround(1024.*z[j]/abs(z[ord[0]])); l+=abs(x[j]);
   }
   auto dp=[&](const row& a){return abs(inner_product(a.begin(),a.end(),x.begin(),T(0)));};
   array<T,8> v{};T mn=INT64_MAX;
   for(int h=0;h<8;h++)mn=min(mn,v[h]=dp(w[h][i]));
   T den=0;int im=0;
   for(int r=0;r<d;r++){auto t=dp(rmat[r]);if(t>den)den=t,im=r;}
   double rat=double(mn-l)/(den+l);
   if(rat>best[num].ratio)best[num]={rat,i,im,den,l,x,v};
  }
 }
 ofstream f(out+"/common.csv");
 f<<"limit,output,ref_index,ref_peak,L1,lower_ratio";
 for(int h=0;h<8;h++)f<<",w"<<h;
 f<<"\n"<<setprecision(15);
 for(auto &[n0,s]:best){
  f<<n0<<","<<s.i*64<<","<<s.imax<<","<<s.denom<<","<<s.l1<<","<<s.ratio;
  for(auto t:s.vals)f<<","<<t;f<<"\n";
  ofstream g(out+"/common-"+to_string(n0)+".txt");
  for(int j=0;j<128;j++)if(s.x[j]!=0)g<<j/2*128+2*k+j%2<<" "<<s.x[j]<<"\n";
  cout<<n0<<" row "<<s.i*64<<" lower "<<s.ratio<<"\n";
 }
}
