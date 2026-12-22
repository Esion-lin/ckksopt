// Rigorous sufficient condition for a Gram difference. d is the dimension.
using mat=vector<vector<H>>;
constexpr int m=128;
// Each inner product in 2^-176 differs by < 2^58. Use shifted centres,
// dividing each by 2^38 (floor). Denominator of the ratio is 1000.
H margin;
bool positive(const mat& r,const mat& w,int c){
 mat u=r;
 H radius=H(m)*(1000+c)*margin;
 for(int i=0;i<m;i++)for(int j=0;j<=i;j++)
    u[i][j]=c*r[i][j]-1000*w[i][j]-(i==j?radius:0);
 for(int i=0;i<m;i++){
   H t=u[i][i]; if(t<=0)return false;
   for(int j=i+1;j<m;j++){
     if(mag(u[j][i])>=(H(1)<<62))return false;
     for(int k=i+1;k<=j;k++){
       if(mag(u[j][k])>=(H(1)<<122))return false;
       u[j][k]-=(u[j][i]*u[k][i])/t;
     }
     u[j][j]-=m-i-1;
   }
 }
 return true;
}
#include "witness.inc"
void blocks(const matrix& R,const matrix& W,int pr=0){
 string prefix=pr==1?"proj-":pr==2?"linear-":"";
 margin=pr?(H(1)<<22)+1:(H(1)<<20)+1;
 ofstream rows(prefix+"blocks.csv"),file(prefix+"witness.csv");
 file<<"stride,block,c,R,W,radius";
 for(int i=0;i<m;i++) file<<",v"<<i;
 file<<"\n";
 rows<<"stride,block,c,lower_c\n";
 for(int s:{1,64}){
    if(pr==1&&s==1)continue;
    int low=10000,high=-1,fail=0;
    for(int b=0;b<64;b++){
      mat r(m,vector<H>(m)),w=r;
      for(int i=0;i<m;i++){
        int u=2*(b*(64/s)+i/2*s)+i%2;
        for(int j=0;j<=i;j++){
          int v=2*(b*(64/s)+j/2*s)+j%2;
          r[i][j]=dot(R[u],R[v])>>38;
          w[i][j]=dot(W[u],W[v])>>38;
        }
      }
      mat check(m,vector<H>(m));for(int i=0;i<m;i++)check[i][i]=H(1)<<38;
      assert(positive(r,check,1000));
      int l=0,h=4000;
      while(l+1<h){
        int c=(l+h)/2;
        if(positive(r,w,c))h=c;else l=c;
      }
      assert(positive(r,w,h));
      int prev=lower(r,w,h,s,b,file);assert(prev>0);
      rows<<s<<","<<b<<","<<h<<","<<prev<<"\n";
      if(h>=1000)fail++;
      low=min(low,h);high=max(high,h);
    }
    cout<<"stride "<<s<<" c=["<<low<<","<<high<<"] not certified better "<<fail<<endl;
 }
}
