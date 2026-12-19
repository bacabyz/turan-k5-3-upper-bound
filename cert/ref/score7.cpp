#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <vector>
#include <string>
#include <immintrin.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
using U=uint64_t;
using I=int64_t;
using W=uint32_t;
constexpr I Scale=I(1)<<48;
constexpr I DEN=2520*Scale;
constexpr int V6=1<<20;
struct Gram {
 int n,cn,nt;
 W* rt;
 I* gr;
 void *map(std::string fn,size_t bytes){
  int fd=open(fn.c_str(),O_RDONLY);assert(fd>=0);
  struct stat s;assert(!fstat(fd,&s)&&s.st_size==(off_t)bytes);
  void *p=mmap(NULL,bytes,PROT_READ,MAP_SHARED,fd,0);assert(p!=MAP_FAILED);close(fd);return p;
 }
 Gram(const std::string& d,int r,int n0,int c,int t):n(n0),cn(c),nt(t){
  auto a=std::to_string(r);
  rt=(W*)map(d+"/route"+a+".u32",size_t(n)*cn*sizeof(W));
  gr=(I*)map(d+"/gram"+a+".i64",size_t(n)*n*nt*sizeof(I));
 }
 inline I val(int c,int a,int b)const{
  const W *v=rt+(unsigned)c*n;
  W x=v[a],y=v[b];
  assert(x<(W)n*nt && y<(W)n*nt && x/n==y/n);
  return gr[U(x)*n+y%n];
 }
};
struct Pick{U c,a[3],b[3];};
static int ix[7][7][7],ii[6][6],ip[6][6][6];
static int tp[720][20],qp[720][15];
static W TL[720][1024],TH[720][1024];
static uint16_t QL[720][128],QH[720][256];
static W canon[V6];
static uint16_t cp[V6];
static std::vector<int> aut6[V6];
static std::vector<W> hosts;
static U coredel[7],linkdel[7],old6,new6;
static U clique[7],qmask6[6];
static W qmOld[6];static uint16_t qmNew[6];
static std::vector<Pick> p1,p3,p5;
static U E(int a,int b,int c){return U(1)<<ix[a][b][c];}
static int pop(U s){return __builtin_popcountll(s);}
static std::vector<int> vs(int S){std::vector<int>x;for(int a=0;a<7;a++)if(S>>a&1)x.push_back(a);return x;}
static void grp(int C,int A,int B,int r){
 auto c=vs(C),a=vs(A),b=vs(B);
 Pick T={};
 for(int i=0;i<r;i++)for(int j=i+1;j<r;j++)for(int k=j+1;k<r;k++)T.c|=E(c[i],c[j],c[k]);
 for(int which=0;which<2;which++){
  const auto& z=which?b:a;U *s=which?T.b:T.a;
  if(r==1){
   for(auto i:z)for(auto j:z)if(i<j)s[0]|=E(c[0],i,j);
   s[1]=E(z[0],z[1],z[2]);
  }else{
   for(unsigned k=0;k<z.size();k++)for(int i=0;i<r;i++)for(int j=i+1;j<r;j++)s[k]|=E(c[i],c[j],z[k]);
   if(r==3)for(auto i:c)s[2]|=E(i,z[0],z[1]);
  }
 }
 (r==1?p1:r==3?p3:p5).push_back(T);
}
static void setup(){
 int ed=0,et=0,el=0;
 for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)ii[a][b]=ii[b][a]=ed++;
 for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)for(int c=b+1;c<7;c++){
  ix[a][b][c]=ix[a][c][b]=ix[b][a][c]=ix[b][c][a]=ix[c][a][b]=ix[c][b][a]=et++;
  if(c<6)ip[a][b][c]=ip[a][c][b]=ip[b][a][c]=ip[b][c][a]=ip[c][a][b]=ip[c][b][a]=el++;
  if(c<6)old6|=E(a,b,c);else new6|=E(a,b,c);
  for(int z=0;z<7;z++)if(z!=a&&z!=b&&z!=c) coredel[z]|=E(a,b,c);else linkdel[z]|=E(a,b,c);
 }
 assert(ed==15&&et==35&&el==20&&pop(old6)==20&&pop(new6)==15);
 for(int s=0;s<7;s++)for(int z=s+1;z<7;z++){
  U b=coredel[s]&coredel[z];
  assert(pop(b)==10);
  clique[s]|=0;
 }
 for(int z=0;z<6;z++)qmOld[z]=_pext_u64(coredel[z]&old6,old6);
 // Four-clique of old points + final vertex gives a five-clique in the extension.
 std::array<int,6> p={0,1,2,3,4,5};
 int k=0;
 do {
  int c=0,d=0;
  for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){
   qp[k][c++]=ii[p[i]][p[j]];
   for(int l=j+1;l<6;l++)tp[k][d++]=ip[p[i]][p[j]][p[l]];
  }
  for(int s=1;s<1024;s++){
   int b=__builtin_ctz(s);
   TL[k][s]=TL[k][s&(s-1)]|(1u<<tp[k][b]);
   TH[k][s]=TH[k][s&(s-1)]|(1u<<tp[k][10+b]);
  }
  for(int s=1;s<128;s++)QL[k][s]=QL[k][s&(s-1)]|(1u<<qp[k][__builtin_ctz(s)]);
  for(int s=1;s<256;s++)QH[k][s]=QH[k][s&(s-1)]|(1u<<qp[k][7+__builtin_ctz(s)]);
  k++;
 } while(std::next_permutation(p.begin(),p.end()));
 assert(k==720);
 std::fill_n(canon,V6,~0u);
 std::fill_n(cp,V6,65535);
 int lab=0;
 // For each representative h, record a permutation from any orbit member TO h.
 uint16_t inv[720]; k=0;
 do {
  int j=0; std::array<int,6> q;for(int l=0;l<6;l++)q[p[l]]=l;
  for(int l=0;l<6;l++){int r=0;for(int t=l+1;t<6;t++)r+=q[t]<q[l];j=j*(6-l)+r;}
  assert(j<720);inv[k++]=j;
 } while(std::next_permutation(p.begin(),p.end()));
 for(W h=0;h<V6;h++){
  if(canon[h]!=~0u)continue;
  bool bad=false;for(int z=0;z<6;z++)if((h&qmOld[z])==qmOld[z])bad=true;
  if(bad)continue;
  hosts.push_back(h);
  for(int j=0;j<720;j++){
   W g=TL[j][h&1023]|TH[j][h>>10];
   if(canon[g]==~0u){canon[g]=h;cp[g]=inv[j];lab++;}
   assert(canon[g]==h);
   if(g==h)aut6[h].push_back(j);
  }
 }
 assert(hosts.size()==2102&&lab==1042642);
 for(int C=0;C<128;C++){
  int r=pop(C),R=127^C;if(r!=1&&r!=3&&r!=5)continue;
  for(int A=R;A;A=(A-1)&R){
   int B=R^A;
   if(A<B&&pop(A)==pop(B))grp(C,A,B,r);
  }
 }
 assert(p1.size()==70&&p3.size()==105&&p5.size()==21);
}
static inline unsigned lm(unsigned x,int p){return QL[p][x&127]|QH[p][x>>7];}
static bool canonical(W h,unsigned ll,U g){
 for(int p:aut6[h])if(lm(ll,p)<ll)return false;
 for(int z=0;z<6;z++){
  unsigned h1=_pext_u64(g,coredel[z]);
  assert(canon[h1]!=~0u);
  if(canon[h1]<h)return false;
  if(canon[h1]==h){
   // pext gathers pairs involving the omitted vertex in lexicographic order.
   unsigned r1=lm(_pext_u64(g,linkdel[z]),cp[h1]);
   for(int p:aut6[h])if(lm(r1,p)<ll)return false;
  }
 }
 return true;
}
static inline I score(U g,const Gram& g1,const Gram& g3,const Gram& g5){
 __int128 n1=0,n3=0,n5=0;
 for(auto &v:p1){
  n1+=g1.val(0,_pext_u64(g,v.a[0])+8*_pext_u64(g,v.a[1]),_pext_u64(g,v.b[0])+8*_pext_u64(g,v.b[1]));
 }
 for(auto &v:p3){
  int a=_pext_u64(g,v.a[0])+8*_pext_u64(g,v.a[1])+64*_pext_u64(g,v.a[2]);
  int b=_pext_u64(g,v.b[0])+8*_pext_u64(g,v.b[1])+64*_pext_u64(g,v.b[2]);
  n3+=g3.val(_pext_u64(g,v.c),a,b);
 }
 for(auto &v:p5)n5+=g5.val(_pext_u64(g,v.c),_pext_u64(g,v.a[0]),_pext_u64(g,v.b[0]));
 const __int128 out=__int128(72)*Scale*pop(g)+__int128(36)*n1+__int128(4)*n3+n5;
 assert(INT64_MIN<=out&&out<=INT64_MAX);
 return I(out);
}
struct Rec{U g;I s;};
int main(int argc,char **argv){
 assert(argc==5);
 setup();
 const std::string d=argv[1];
 Gram g1(d,1,16,1,1),g3(d,3,512,2,2),g5(d,5,1024,1024,33);
 int lo=atoi(argv[2]),hi=atoi(argv[3]);assert(0<=lo&&lo<hi&&hi<=(int)hosts.size());
 FILE *f=fopen(argv[4],"wb");assert(f);
 setvbuf(f,NULL,_IOFBF,1<<20);
 I best=INT64_MIN;U bx=0;long long count=0;
 for(int j=lo;j<hi;j++){
  W h=hosts[j];U b0=_pdep_u64(h,old6);unsigned B[15],n=0;
  for(int a=0;a<6;a++)for(int b=a+1;b<6;b++){
   U K0=coredel[a]&coredel[b]&old6;
   if((K0&b0)!=K0)continue;
   U J=coredel[a]&coredel[b]&new6;
   B[n++]=_pext_u64(J,new6);
   assert(pop(B[n-1])==6);
  }
  for(unsigned l=0;l<32768;l++){
   bool ok=true;
   for(unsigned i=0;i<n;i++)if((B[i]&l)==B[i]){ok=false;break;}
   if(!ok)continue;
   U g=b0|_pdep_u64(l,new6);
   if(!canonical(h,l,g))continue;
   I s=score(g,g1,g3,g5);
   if(s>best){best=s;bx=g;}
   Rec row={g,s};assert(fwrite(&row,sizeof(Rec),1,f)==1);count++;
  }
 }
 assert(fclose(f)==0);
 printf("SCORE7 PASS hosts %d %d unique %lld max %lld/%lld %.12Lf mask %llu\n",lo,hi,count,(long long)best,(long long)DEN,(long double)best/DEN,(unsigned long long)bx);
 return 0;
}
