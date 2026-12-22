#include "axes.cpp"
// one-sided Schur complement enclosure of the Gram difference
using Mat=vector<vector<H>>;
bool cert(Mat x,const Mat& w,int mil){
 int m=x.size();
 for(int i=0;i<m;i++)for(int j=0;j<=i;j++){
   x[i][j]=mil*x[i][j]-1000*w[i][j]-(i==j?H(m)*(1000+mil)*(1<<21):0);
 }
 for(int i=0;i<m;i++){
   H p=x[i][i];if(p<=0)return false;
   for(int j=i+1;j<m;j++){
     if(mag(x[j][i])>=(H(1)<<62))return false;
     for(int k=i+1;k<=j;k++){
        if(mag(x[j][k])>=(H(1)<<122))return false;
        x[j][k]-=x[j][i]*x[k][i]/p;
     }
     x[j][j]-=m-i-1;
   }
 }
 return true;
}
int main(int argc,char **argv){
 int width=128,stride=64;
 if(argc>=3){width=stoi(argv[1]);stride=stoi(argv[2]);}
 int m=2*width;
 assert(width<=256&&stride>=1&&n%stride==0);
 ifstream a("tmp/base.bin",ios::binary),b("revision/tmp/test.bin",ios::binary);
 auto r=make(a,0),w=make(b,1);
 for(auto z:{&r,&w})for(auto&x:*z)assert(ss(x)<(H(1)<<82));
 ofstream out("revision/window"+to_string(width)+"-"+to_string(stride)+".csv");
 out<<"start,length,squared_milli\n";
 int high=0,fail=0;
 for(int t=0;t<n;t+=stride){
   Mat R(m,vector<H>(m)),W=R;
   for(int i=0;i<m;i++){
     int u=(2*t+i)%d;
     for(int j=0;j<=i;j++){
       int v=(2*t+j)%d;
       R[i][j]=dot(r[u],r[v])>>38;
       W[i][j]=dot(w[u],w[v])>>38;
     }
   }
   int l=0,h=2000;
   while(l+1<h){int mid=(l+h)/2;if(cert(R,W,mid))h=mid;else l=mid;}
   assert(cert(R,W,h));high=max(high,h);fail+=h>1000;
   out<<t<<","<<width<<","<<h<<"\n";
 }
 cout<<"width "<<width<<" stride "<<stride<<" max squared milli "<<high<<" not certified "<<fail<<endl;
}
