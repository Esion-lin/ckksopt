#define main quick_main
#include "screen.cpp"
#undef main

int main(){
 init();
 string base="iterations/34", out="iterations/35";
 const string choices[8]={"iterations/33",base,out+"/s2048",out+"/s4096",out+"/s6144",out+"/s8192",out+"/s10240",out+"/s12288"};
 auto R=build(base,false);
 V rp(d);
 for(int t=0;t<d;t++)rp[t]=peak(R[t]);
 double worst[8][64]={},rms[8][64]={};
 int fails[8][64]={},ax[8][64]={},row[8][64]={};
 ofstream o(out+"/envelope.csv");
 o<<"option,k,worst_ratio,axis,output,violations,squared_mass\n"<<setprecision(15);
 for(int h=0;h<8;h++){
  auto W=build(base,true,choices[h]);
  for(int t=0;t<d;t++){
   double pk[64]={};int idx[64]={};
   for(int r=0;r<d;r++){
    int k=(t/2-r)&63;
    double x=abs(W[t][r]);
    if(x>pk[k])pk[k]=x,idx[k]=r;
    rms[h][k]+=x*x;
   }
   for(int k=0;k<64;k++){
    double a=pk[k]/rp[t];
    fails[h][k]+=a>1;
    if(a>worst[h][k])worst[h][k]=a,ax[h][k]=t,row[h][k]=idx[k];
   }
  }
  for(int k=0;k<64;k++)o<<h<<","<<k<<","<<worst[h][k]<<","<<ax[h][k]<<","<<row[h][k]<<","<<fails[h][k]<<","<<rms[h][k]<<"\n";
  cout<<"option "<<h<<" complete"<<endl;
 }
 ofstream w(out+"/W1.bin",ios::binary);
 ofstream choice(out+"/choice.csv");
 choice<<"k,option,local_min,selected_ratio,violations\n"<<setprecision(15);
 double bound=0,local[64];int witness=-1;
 for(int k=0;k<64;k++){
  local[k]=1e9;
  for(int h=0;h<8;h++)local[k]=min(local[k],worst[h][k]);
  if(local[k]>bound)bound=local[k],witness=k;
 }
 for(int k=0;k<64;k++){
  // First global minimax, then minimum per-axis-diagonal violations, then least energy
  int sel=-1;
  for(int h=0;h<8;h++)if(worst[h][k]<=bound){
   if(sel<0||fails[h][k]<fails[sel][k]||(fails[h][k]==fails[sel][k]&&rms[h][k]<rms[sel][k]))sel=h;
  }
  assert(sel>=0);
  choice<<k<<","<<sel<<","<<local[k]<<","<<worst[sel][k]<<","<<fails[sel][k]<<"\n";
  ifstream b(choices[sel]+"/W1.bin",ios::binary);
  vector<int64_t> rec(1+2*S);
  b.seekg(k*8LL*rec.size());
  b.read((char*)rec.data(),8*rec.size());assert(b&&rec[0]==k);
  w.write((char*)rec.data(),8*rec.size());
 }
 cout<<setprecision(14)<<"optimal basis worst ratio "<<bound<<" unavoidable diagonal "<<witness<<endl;
 w.close();choice.close();o.close();
 auto M=build(base,true,out);
 assess(R,M,out);
}
