// Select via floating LDL, verify via integer quadratic form with rigorous margins.
#include <cmath>
int lower(const mat& r,const mat& w,int h,int s,int b,ofstream& file){
 for(int c=h-1;c>0 && c>h-100;c--){
    double u[m][m]={},x[m]={};
    for(int i=0;i<m;i++)for(int j=0;j<=i;j++)
       u[i][j]=double(c*r[i][j]-1000*w[i][j]);
    int p=0;
    for(;p<m;p++){
       if(u[p][p]<=0)break;
       for(int i=p+1;i<m;i++)for(int j=p+1;j<=i;j++)u[i][j]-=u[i][p]*u[j][p]/u[p][p];
    }
    if(p>=m)continue;
    x[p]=1;double peak=1;
    for(int i=p-1;i>=0;i--){
       for(int j=i+1;j<=p;j++)x[i]-=u[j][i]*x[j];
       x[i]/=u[i][i];peak=max(peak,abs(x[i]));
    }
    assert(isfinite(peak));
    H a=0,g=0,t=0;
    L v[m];
    for(int i=0;i<m;i++){
       v[i]=llround(x[i]*(32767/peak));assert(mag(v[i])<=32767);
       t+=mag(v[i]);
       for(int j=0;j<=i;j++){
          H q=H(v[i])*v[j]*(1+(j!=i));
          a+=q*r[i][j];g+=q*w[i][j];
       }
    }
    H radius=t*t*margin;
    if(1000*(g-radius)<=c*(a+radius))continue;
    file<<s<<","<<b<<","<<c<<","<<dec(a)<<","<<dec(g)<<","<<dec(radius);
    for(L z:v)file<<","<<z;
    file<<"\n";
    return c;
 }
 return -1;
}
