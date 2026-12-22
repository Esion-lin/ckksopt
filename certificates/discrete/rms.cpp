#define main screen_main
#include "screen.cpp"
#undef main
#include <Accelerate/Accelerate.h>
#include <numeric>
#include <random>
constexpr int L=128;
constexpr int HN=8;
using ar=array<double,L>;
using G=array<ar,L>;
const int residues[]={38,44,47,60,0,7,13,21,32,54};
struct Set{
 G base{};
 vector<G> mats;
 Set():mats(64*HN){}
};
void collect(Set& Z,const Matrix&M,int c,int h){
 // Each cluster of outputs uses one and only one B diagonal.
 G x{};
 for(int k=0;k<64;k++){
  for(int i=0;i<L;i++)for(int j=0;j<L;j++)
    x[i][j]=ldexp(M[i/2*128+2*c+i%2][((c-k)&63)+j*64],52);
  G& dst=h<0?Z.base:Z.mats[k*HN+h];
  cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasTrans,L,L,L,1.,x[0].data(),L,x[0].data(),L,h<0?1.:0.,dst[0].data(),L);
 }
}
void transform(const G& a,const ar&x,ar&v){
 cblas_dgemv(CblasRowMajor,CblasNoTrans,L,L,1.,a[0].data(),L,x.data(),1,0.,v.data(),1);
}
double ip(const ar& x,const ar&y){return inner_product(x.begin(),x.end(),y.begin(),0.);}
void solve(Set& z,int c,string path){
 G mi{};
 for(int i=0;i<L;i++)for(int j=0;j<=i;j++){
  double sum=z.base[i][j];
  for(int k=0;k<j;k++)sum-=mi[i][k]*mi[j][k];
  assert(j<i||sum>0);mi[i][j]=i==j?sqrt(sum):sum/mi[j][j];
 }
 auto inverse=[&](ar& v){
  for(int i=0;i<L;i++){
   for(int k=0;k<i;k++)v[i]-=mi[i][k]*v[k];v[i]/=mi[i][i];
  }
  for(int i=L-1;i>=0;i--){
   for(int k=L-1;k>i;k--)v[i]-=mi[k][i]*v[k];v[i]/=mi[i][i];
  }
 };
 mt19937 gen(339);ar bestX{};double best=0;
 for(int b=0;b<2;b++){
  ar x;for(double&v:x)v=gen()%2?1:-1;
  for(int t=0;t<90;t++){
   ar y{},r{},term[HN];transform(z.base,x,r);
   double den=ip(x,r),num=0;
   for(int k=0;k<64;k++){
    double v[HN],mn=1e55,sum=0;
    for(int h=0;h<HN;h++){
     transform(z.mats[HN*k+h],x,term[h]);v[h]=ip(x,term[h]);mn=min(mn,v[h]);
    }
    for(int h=0;h<HN;h++){v[h]=exp(-(v[h]-mn)*64/den*(t<12?0:t<35?20:t<60?100:500));sum+=v[h];}
    num+=mn;
    for(int h=0;h<HN;h++)for(int j=0;j<L;j++)y[j]+=v[h]/sum*term[h][j];
   }
   if(num/den>best){best=num/den;bestX=x;}
   inverse(y);
   for(int i=0;i<L;i++)x[i]=y[i]+(t>=60?4:0)*x[i];
   double norm=sqrt(ip(x,x));for(auto&v:x)v/=norm;
  }
 }
 string tag=path+"/rms-"+to_string(c)+".txt";
 ofstream f(tag);for(int j=0;j<L;j++)f<<128*(j/2)+2*c+(j&1)<<" "<<llround(1048576*bestX[j])<<"\n";
 cout<<"residue "<<c<<" numerical worst-choice RMSE lower estimate "<<sqrt(best)<<endl;
}
int main(){
 init();
 string base="iterations/34", out="iterations/35";
 const string choices[8]={"iterations/33",base,out+"/s2048",out+"/s4096",out+"/s6144",out+"/s8192",out+"/s10240",out+"/s12288"};
 vector<Set> all(size(residues));
 for(int h=-1;h<8;h++){
  auto M=build(base,h>=0,h<0?"":choices[h]);
  for(int k=0;k<size(residues);k++)collect(all[k],M,residues[k],h);
  cout<<"loaded "<<h<<endl;
 }
 for(int k=0;k<size(residues);k++)solve(all[k],residues[k],out);
}
