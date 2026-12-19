#define SKIP_LOOKUP_MAIN
#include "lookup7.cpp"
#include <chrono>
using namespace std;
static int i8[8][8][8],sub8[8],ia[8],ib[8];
static U keep6[8],keepL[8],embed7,link7,face6,swapx,swapy,pinx,piny,pinxy;
static constexpr int Z=32768;
static I *S;
static vector<uint16_t> sec[2102];
static inline U E8(int a,int b,int c){return U(1)<<i8[a][b][c];}
static void init8(){
 int z=0;for(int a=0;a<8;a++)for(int b=a+1;b<8;b++)for(int c=b+1;c<8;c++){
  i8[a][b][c]=i8[a][c][b]=i8[b][a][c]=i8[b][c][a]=i8[c][a][b]=i8[c][b][a]=z++;
  if(c<7)embed7|=E8(a,b,c);
  else if(b<6)link7|=E8(a,b,c);
  else face6|=E8(a,b,c);
  if(c==6)swapx|=E8(a,b,c);
  if(c==7&&b!=6)swapy|=E8(a,b,c);
 }
 assert(z==56&&pop(embed7)==35&&pop(link7)==15&&pop(face6)==6&&pop(swapx)==15&&pop(swapy)==15);
 for(int a=0;a<8;a++){
  int b=(a==7?6:7);sub8[a]=b;
  for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++){
   if(a==i||a==j||a==k)continue;
   if(b==i||b==j||b==k)keepL[a]|=E8(i,j,k);else keep6[a]|=E8(i,j,k);
  }
  assert(pop(keep6[a])==20&&pop(keepL[a])==15);
 }
}
static inline I look(U g,int a){
 W h=_pext_u64(g,keep6[a]),b=canon[h];if(b==~0u)return BAD;
 unsigned r=lm(_pext_u64(g,keepL[a]),cp[h]);
 return S[size_t(hi6[b])*Z+r];
}
static inline U core7(U g,int a){
 U h=0;int w=0;for(int i=0;i<8;i++)if(i!=a)for(int j=i+1;j<8;j++)if(j!=a)for(int k=j+1;k<8;k++)if(k!=a)
 h|=U(bool(g&E8(i,j,k)))<<w++;
 assert(w==35);return h;
}
struct A7{U gh;U mask;W h;unsigned l;I s;};
static vector<A7> list7(I low){
 vector<A7> L;
 for(int j=0;j<2102;j+=60){
  auto fn=string("seven-final/")+to_string(j)+".bin";
  FILE *f=fopen(fn.c_str(),"rb");assert(f);
  Rec bb[4096];
  while(size_t m=fread(bb,sizeof(Rec),4096,f)){
   for(size_t k=0;k<m;k++){
    U g=bb[k].g;W h=_pext_u64(g,old6);unsigned l=_pext_u64(g,new6);
    I s=S[Z*size_t(hi6[h])+l];
    if(s>=low)L.push_back({g,_pdep_u64(g,embed7),h,l,s});
   }
  }
  fclose(f);
 }
 sort(L.begin(),L.end(),[](const auto &a,const auto &b){return a.s==b.s?a.gh<b.gh:a.s>b.s;});
 return L;
}
static void side_lists(const vector<A7>& A,I q,int lo,int hi){
 array<I,2102> max0;
 max0.fill(BAD);
 for(int j=lo;j<hi;j++){
  auto &a=A[j];int h=hi6[a.h];
  max0[h]=max(max0[h],a.s);
 }
 for(int h=0;h<2102;h++){
  I u=max0[h];if(u==BAD)continue;
  auto &B=sec[h];const I*a=S+size_t(h)*Z;
  for(int l=0;l<Z;l++)if(a[l]>=8*q-7*u)B.push_back(l);
  sort(B.begin(),B.end(),[a](uint16_t i,uint16_t j){return a[i]<a[j];});
 }
}
#ifndef SKIP_LIFT_MAIN
int main(int argc,char**argv){
 assert(argc==7||argc==8);
 setup();init8();for(size_t i=0;i<hosts.size();i++)hi6[hosts[i]]=i;
 I target=atoll(argv[1]),outside=atoll(argv[2]);assert(0<outside&&outside<=target&&target<ZS);
 int jlo=atoi(argv[3]),jhi=atoi(argv[4]),mode=atoi(argv[6]);assert(0<=jlo&&jlo<jhi&&(mode==0||mode==1));
 int fd=open(argc==8?argv[7]:"lookup7.i64",O_RDONLY);assert(fd>=0);
 struct stat st;assert(!fstat(fd,&st)&&(size_t)st.st_size==hosts.size()*Z*sizeof(I));
 S=(I*)mmap(NULL,st.st_size,PROT_READ,MAP_SHARED,fd,0);assert(S!=MAP_FAILED);close(fd);
 auto A=list7(outside);int NA=A.size();jhi=min(jhi,NA);assert(jlo<=jhi);
 FILE*f=fopen(argv[5],"wb");assert(f);
 if(!NA){printf("8 FRONT 0 lo 0 hi 0 cutoff %" PRId64 " global 0\n",outside);printf("8 BASE PASS lo 0 hi 0 pairs 0 visit 0 picked 0 max -1 mask 0\n");return !fclose(f)?0:1;}
 I global=A[0].s;
 side_lists(A,outside,jlo,jhi);
 vector<U> face(64);for(int r=0;r<64;r++)face[r]=_pdep_u64(r,face6);
 long long pair=0,visit=0,picked=0;I best=-1;U bx=0;
 printf("8 FRONT %d lo %d hi %d cutoff %" PRId64 " global %" PRId64 "\n",NA,jlo,jhi,outside,global);fflush(stdout);
 for(int j=jlo;j<jhi;j++){
  auto [h7,g0,h,l,u]=A[j];
  auto &B=sec[hi6[h]]; const I* row=S+size_t(hi6[h])*Z;
  auto it=lower_bound(B.begin(),B.end(),8*outside-7*u,[row](uint16_t i,I x){return row[i]<x;});
  for(;it!=B.end()&&row[*it]<=u;it++){
   unsigned b=*it;I v=row[b];pair++;
   // Omit ordering by b when u=v: the canonical chosen 7 can force its link to be bigger.
   U g=g0|_pdep_u64(b,link7);
   // Conditional on both links, six remaining positions vary only in
   // triples {i,6,7}. For each deletion of old i, its mask ignores bit i.
   I val[6][32]={};
   memset(val,0x80,sizeof(val));
   I lim=8*outside-u-v;
   for(int r=0;r<64;r++){
    U G=g|face[r];
    I z=0;
    bool ok=true;
    visit++;
    for(int i=0;i<6;i++){
     unsigned s=_pext_u32(r,63^(1<<i));
     I &w=val[i][s];
     if(w==I(0x8080808080808080ull))w=look(G,i);
     if(w==BAD||w>u){ok=false;break;}
     z+=w;
     if(z+(5-i)*u<lim){ok=false;break;}
    }
    if(!ok)continue;
    z+=u+v;
    if(z>best){best=z;bx=G;}
    if(z>=8*target||mode==1){
     Rec o={G,z};assert(fwrite(&o,sizeof(Rec),1,f)==1);picked++;
    }
   }
  }
  if(j%100==99){printf("8 PROGRESS %d pairs %lld visit %lld picked %lld best %" PRId64 " mask %" PRIu64 "\n",j+1,pair,visit,picked,best,bx);fflush(stdout);}
 }
 assert(!fclose(f));
 printf("8 BASE PASS lo %d hi %d pairs %lld visit %lld picked %lld max %" PRId64 " mask %" PRIu64 "\n",jlo,jhi,pair,visit,picked,best,bx);
}
#endif
