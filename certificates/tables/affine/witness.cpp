#include "axes.cpp"
#include <cmath>
#include <iomanip>
using A=vector<double>;
using Grid=vector<A>;
Grid gram(const matrix& r,const vector<int>& sel){
 int k=sel.size();Grid X(k,A(d)),Z(k,A(k));
 for(int i=0;i<k;i++)for(int u=0;u<d;u++)X[i][u]=ldexp(double(r[sel[i]][u]),-39);
 for(int i=0;i<k;i++)for(int j=0;j<=i;j++){
    double x=0;for(int u=0;u<d;u++)x+=X[i][u]*X[j][u];
    Z[i][j]=Z[j][i]=x;
 }
 return Z;
}
void find(const matrix& r,const matrix& w,vector<int>& sel,string pre){
 auto R=gram(r,sel),W=gram(w,sel);
 int k=sel.size();
 // Inverse iteration for the largest generalized ratio. Used only to choose x.
 for(int i=0;i<k;i++)for(int j=0;j<=i;j++){
    double s=R[i][j];for(int h=0;h<j;h++)s-=R[i][h]*R[j][h];
    if(j<i)R[i][j]=s/R[j][j];
    else{assert(s>0);R[i][i]=sqrt(s);}
 }
 A v(k);for(int u=0;u<k;u++)v[u]=cos(u+1.);
 for(int i=0;i<160;i++){
    A t(k);
    for(int j=0;j<k;j++)for(int u=0;u<k;u++)t[j]+=W[j][u]*v[u];
    double peak=0;
    for(int j=0;j<k;j++){
       for(int u=0;u<j;u++)t[j]-=R[j][u]*t[u];
       t[j]/=R[j][j];
    }
    for(int j=k-1;j>=0;j--){
       for(int u=j+1;u<k;u++)t[j]-=R[u][j]*t[u];
       t[j]/=R[j][j];peak=max(peak,abs(t[j]));
    }
    for(int j=0;j<k;j++)v[j]=t[j]/peak;
 }
 ofstream file(pre+"x.txt");assert(file);
 for(int j=0;j<k;j++){L z=llround(v[j]*32767);if(z)file<<sel[j]<<" "<<z<<"\n";}
}
int main(int argc,char**argv){
 string pre=argc>1&&string(argv[1])=="revision"?"revision/":"";
 ifstream a("tmp/base.bin",ios::binary),b(pre+"tmp/test.bin",ios::binary);
 auto R=make(a,0),W=make(b,1);
 if(argc>2&&string(argv[2])=="find"){
    vector<int> sel;
    for(int j:{38,44,47,60})for(int k=0;k<64;k++)for(int t=0;t<=1;t++)sel.push_back(2*(k*64+j)+t);
    find(R,W,sel,pre);
 }
 ifstream file(argc>=4?string(argv[3]):pre+"x.txt");assert(file);
 vector<H> x(d),y(d);
 int j;L c,l1=0;vector<int> seen(d);
 while(file>>j>>c){
    assert(0<=j&&j<d&&!seen[j]++&&mag(c)<=32767);
    l1+=abs(c);
    for(int u=0;u<d;u++){x[u]+=H(c)*R[j][u];y[u]+=H(c)*W[j][u];}
 }
 assert(file.eof()&&l1>0);
 cout<<"l1 "<<l1<<endl;
 for(auto v:{&x,&y}){
   H pk=0;int pos=0;
   for(int u=0;u<d;u++)if(mag((*v)[u])>pk){pk=mag((*v)[u]);pos=u;}
   cout<<pos<<" "<<dec(pk)<<"\n";
   for(auto z:*v)cout<<dec(z)<<"\n";
 }
}
