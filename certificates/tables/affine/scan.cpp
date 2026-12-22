#include "axes.cpp"
#include <cmath>
#include <iomanip>
int main(int argc,char**argv){
 string dir=argc==2?string(argv[1])+"/":"";
 ifstream a("tmp/base.bin",ios::binary),b(dir+"tmp/test.bin",ios::binary);
 auto r=make(a,0),w=make(b,1);
 double best=0,bmax=0;int ir=0,im=0;int worse=0,wm=0;
 ofstream out(dir+"axes.csv");out<<"axis,r2,w2,rmax,wmax\n";
 for(int i=0;i<d;i++){
   L v=0,u=0;for(int t=0;t<d;t++){v=max(v,abs(r[i][t]));u=max(u,abs(w[i][t]));}
   auto e=ss(r[i]),f=ss(w[i]);
   assert(e>0&&v>0);
   out<<i<<","<<dec(e)<<","<<dec(f)<<","<<v<<","<<u<<"\n";
   double c=sqrt(double(f)/double(e)),x=double(u)/v;
   if(c>best)best=c,ir=i;
   if(x>bmax)bmax=x,im=i;
   worse+=f>e;wm+=u>v;
 }
 cout<<setprecision(14)<<"axes rmse "<<ir<<" "<<best<<" worse "<<worse<<" max "<<im<<" "<<bmax<<" worse "<<wm<<endl;
}
