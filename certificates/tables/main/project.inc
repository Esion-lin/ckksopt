L Kx[64][64],Ky[64][64];
void setK(const table& B){
 for(int l=0;l<64;l++)for(int c=0;c<64;c++){
   auto q=B[(l-c+64)%64][c+(c>l?d:0)];
   Kx[l][c]=q.a>>8;Ky[l][c]=q.b>>8;
   assert(mag(Kx[l][c])<(1LL<<34)&&mag(Ky[l][c])<(1LL<<34));
 }
}
void project(matrix& W,bool linear){
 Vec part{};
 for(int pair=0;pair<d;pair+=2){
    auto &x=W[pair],&y=W[pair+1];
    if(linear){
       for(int r=0;r<n;r++){
          part[r]=(x[r]+y[r+n])/2;
          part[r+n]=(x[r+n]-y[r])/2;
       }
    }
 for(int j=pair;j<pair+(linear?1:2);j++){
    int l=j/2%64;
    auto& v=linear?part:W[j];
    for(int a=0;a<n;a+=64)for(int s=0;s<2;s++){
       int t=s?l+1:0,h=s?64:l+1;
       if(t==h)continue;
       H re=0,im=0,f=0;
       for(int c=t;c<h;c++){
          H x=Kx[l][c],y=Ky[l][c];
          re+=x*v[a+c]+y*v[a+c+n];
          im+=x*v[a+c+n]-y*v[a+c];
          f+=x*x+y*y;
       }
       assert(f>0);
       for(int c=t;c<h;c++){
          H x=Kx[l][c],y=Ky[l][c];
          H b1=(x*re-y*im)/f, b2=(x*im+y*re)/f;
          H u=W[j][a+c]-b1;
          H w=W[j][a+c+n]-b2;
          if(linear){
             W[j+1][a+c]+=L(b2);
             W[j+1][a+c+n]-=L(b1);
          }
          assert(mag(u)<(H(1)<<46)&&mag(w)<(H(1)<<46));
          W[j][a+c]=L(u);W[j][a+c+n]=L(w);
       }
    }
    assert(ss(W[j])<(H(1)<<84));
    if(linear)assert(ss(W[j+1])<(H(1)<<84));
 }
 }
}
