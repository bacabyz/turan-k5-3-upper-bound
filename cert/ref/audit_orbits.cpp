#define SKIP_LIFT_MAIN
#include "lift8.cpp"
int main(int argc,char**argv){
 assert(argc>=2);
 setup();
 long long cnt[36]={},label[36]={};U n=0;
 for(int i=1;i<argc;i++){
  FILE*f=fopen(argv[i],"rb");assert(f);
  Rec T[4096];
  while(size_t m=fread(T,sizeof(Rec),4096,f)){
   for(size_t z=0;z<m;z++){
    U g=T[z].g;W h=_pext_u64(g,old6);unsigned r=_pext_u64(g,new6);
    assert(canon[h]==h);
    int a=0;
    for(int v=0;v<7;v++){
     W k=_pext_u64(g,coredel[v]);
     if(canon[k]!=h)continue;
     unsigned y=lm(_pext_u64(g,linkdel[v]),cp[k]);
     for(int p:aut6[h])a+=(lm(y,p)==r);
    }
    assert(a>0&&5040%a==0);
    auto e=pop(g);cnt[e]++;label[e]+=5040/a;n++;
   }
  }
  fclose(f);
 }
 assert(n==6870284);
 for(int j=0;j<36;j++)printf("%d %lld %lld\n",j,cnt[j],label[j]);
}
