#define main score7_main
#include "score7.cpp"
#undef main
#include <cinttypes>
constexpr I ZS=1000000000000LL;
constexpr I BAD=INT64_MIN;
static uint16_t hi6[V6];
static std::pair<W,unsigned> id7(U g){
 W h=~0u;unsigned r=32768;
 for(int z=0;z<7;z++){
  unsigned h0=_pext_u64(g,coredel[z]);W a=canon[h0];assert(a!=~0u);
  if(a>h)continue;
  if(a<h){h=a;r=32768;}
  unsigned b=lm(_pext_u64(g,linkdel[z]),cp[h0]);
  for(int p:aut6[h])r=std::min(r,lm(b,p));
 }
 assert(r<32768);
 return {h,r};
}
static void pack(std::string s,std::string q,bool ticks=false){
 std::vector<I>A(hosts.size()*32768,BAD);
 for(size_t i=0;i<hosts.size();i++)hi6[hosts[i]]=i;
 long long all=0;I max=-1;
 for(int j=0;j<2102;j+=60){
  auto fn=s+"/"+std::to_string(j)+".bin";
  FILE*f=fopen(fn.c_str(),"rb");assert(f);
  Rec rows[4096];
  while(size_t m=fread(rows,sizeof(Rec),4096,f)){
   all+=m;
   for(size_t k=0;k<m;k++){
    const U g=rows[k].g;const I x=rows[k].s;
    I floor=ticks?x:(I)((__int128(x)*ZS+DEN-1)/DEN);
    assert(ticks?(floor>-10000*ZS&&floor<10000*ZS):(x>=0&&floor>=0&&floor<=ZS));
    W h=_pext_u64(g,old6);
    unsigned r=_pext_u64(g,new6);
    assert(canon[h]==h&&canonical(h,r,g));
    I &v=A[(size_t(hi6[h])<<15)+r];assert(v==BAD);
    v=floor;max=std::max(v,max);
   }
  }
  fclose(f);
 }
 assert(all==6870284);
 fprintf(stderr,"CANON SCORES %lld %" PRId64 " max\n",all,max);
 long long n=0;
 FILE *f=fopen(q.c_str(),"wb");assert(f);
 std::vector<I> T(32768,BAD);
 for(size_t j=0;j<hosts.size();j++){
  std::fill(T.begin(),T.end(),BAD);
  W h=hosts[j];U b0=_pdep_u64(h,old6);unsigned B[15],m=0;
  for(int a=0;a<6;a++)for(int b=a+1;b<6;b++){
   U K0=coredel[a]&coredel[b]&old6;
   if((K0&b0)!=K0)continue;
   B[m++]=_pext_u64(coredel[a]&coredel[b]&new6,new6);
  }
  for(unsigned r=0;r<32768;r++){
   bool ok=true;for(unsigned i=0;i<m;i++)if((r&B[i])==B[i]){ok=false;break;}
   if(!ok)continue;
   auto [i,k]=id7(b0|_pdep_u64(r,new6));
   I x=A[(size_t(hi6[i])<<15)+k];assert(x!=BAD);
   T[r]=x;n++;
  }
  assert(fwrite(T.data(),sizeof(I),T.size(),f)==T.size());
 }
 assert(!fclose(f));
 printf("LOOKUP7 PASS %lld canonical %lld represented %zu slots max %" PRId64 "\n",all,n,A.size(),max);
}
#ifndef SKIP_LOOKUP_MAIN
int main(int argc,char**argv){
 assert(argc==3||argc==4);
 setup();pack(argv[1],argv[2],argc==4);
}
#endif
