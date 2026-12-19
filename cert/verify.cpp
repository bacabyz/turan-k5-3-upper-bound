#include <bits/stdc++.h>
#define SKIP_024_MAIN
#include "ref/rank024.cpp"
using J=__int128_t;
using V=array<I,8>;
constexpr int NMARK=10569,Q=10000000;
constexpr I WS=1000000000000LL,BW=1000000000LL,VW=100000000LL;
constexpr J UNIT=J(WS)*Q;
constexpr int SCALE=int(UNIT/VW/VW);
static_assert(SCALE*J(VW)*VW==UNIT);
static int q;
static I alpha[NMARK],d[36];
static uint16_t id6[V6][6];
static J gain[2102];
static unordered_map<int,V> vec[4];
using OV=array<I,15>;
static unordered_map<int,OV> eqm;
static V dense4[25137];
struct M6{U core,ext[2],edge[6];};
static vector<M6> R6;
static void init(){
 setup_small();setup();assert(hosts.size()==2102);for(size_t i=0;i<hosts.size();i++)hi6[hosts[i]]=i;
 vector<array<int,6>> perms;
 array<int,6> p={0,1,2,3,4,5};do perms.push_back(p);while(next_permutation(p.begin(),p.end()));
 vector<array<int,6>> ids(hosts.size());int nm=0;
 for(unsigned i=0;i<hosts.size();i++){
  W h=hosts[i];auto &z=ids[i];
  for(int j=0;j<6;j++){
   int a=j;for(int r:aut6[h])a=min(a,perms[r][j]);
   z[j]=(a==j?nm++:z[a]);
  }
 }
 assert(nm==NMARK);
 for(int g=0;g<V6;g++)if(canon[g]!=~0u){
  auto &z=ids[hi6[canon[g]]];
  for(int j=0;j<6;j++)id6[g][j]=z[perms[cp[g]][j]];
 }
 for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){
  auto a=pts(255^(1<<i)^(1<<j));M6 r={};
  for(int x=0;x<6;x++){
   r.edge[x]=E8(a[x],i,j);
   for(int y=x+1;y<6;y++){
    r.ext[0]|=E8(a[x],a[y],i);r.ext[1]|=E8(a[x],a[y],j);
    for(int z=y+1;z<6;z++)r.core|=E8(a[x],a[y],a[z]);
   }
  }
  R6.push_back(r);
 }
 assert(R6.size()==28);
}

static constexpr I LC=10000000;static I shift5[NMARK];
static uint16_t ids5[1024][1024];
static void m5init(){
 int c5=0,f5=0;
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)(k==5?f5:c5)|=1<<ip[i][j][k];
 for(int i=0;i<1024;i++)for(int j=0;j<1024;j++)ids5[i][j]=id6[_pdep_u32(i,c5)|_pdep_u32(j,f5)][5];
}

static constexpr int N13=1040;
static I shift13[N13];static int ids13[N13];
static void m13init(){
 for(int i=0;i<16;i++)ids13[i]=(i&8)+((1<<pop(i&7))-1);
 // bits for root pairs are 01,02,12, whose complementary indices are 2,1,0.
 for(int u=0;u<1024;u++){
  int lo=u;
  for(int s=0;s<2;s++){
   array<int,3> p={0,1,2};
   do {
    int b=u&512;
    for(int i=0;i<3;i++){
     b|=((u>>(6+i))&1)<<(6+p[i]);
     for(int j=0;j<2;j++)b|=((u>>(3*j+2-i))&1)<<(3*(j^s)+2-p[i]);
    }
    lo=min(lo,b);
   }while(next_permutation(p.begin(),p.end()));
  }
  ids13[16+u]=16+lo;
 }
}
static constexpr int FH=1000000,KTRI=3;
using FT=array<I,KTRI>;
static FT hats[NMARK];
static I hnorm[NMARK],adjusted[NMARK];
struct ExtTri{U e;array<int,3> r,i;};
static vector<ExtTri> triples;
static void init3(){
 for(int a=0;a<8;a++)for(int b=a+1;b<8;b++)for(int c=b+1;c<8;c++){
   ExtTri t={};t.e=E8(a,b,c);int k=0;
   for(int j=0;j<28;j++)for(int i=0;i<6;i++)if(R6[j].edge[i]==t.e){
    assert(k<3);t.r[k]=j;t.i[k++]=i;
   }
   assert(k==3);triples.push_back(t);
 }
 assert(triples.size()==56);
}
template<class F>static void foreach3(U g,F f){
 const uint16_t*ids[28];
 for(int j=0;j<28;j++)ids[j]=id6[_pext_u64(g,R6[j].core)];
 for(auto&t:triples){
  int a=ids[t.r[0]][t.i[0]],b=ids[t.r[1]][t.i[1]],c=ids[t.r[2]][t.i[2]];
  f(a,b,c,bool(g&t.e));
 }
}
static J corr3(U g){
 J k=0;
 foreach3(g,[&](int a,int b,int c,bool face){
   J z=0;
   for(int j=0;j<KTRI;j++){
    I x=hats[a][j],y=hats[b][j],w=hats[c][j];
    z+=J(FH)*(x*y+y*w+w*x)+J(x)*y*w;
   }
   k+=5*z*(q-(face?Q:0));
 });
 return k;
}

static void cfg(const char*file){m13init();init3();
 m5init();ifstream f(file);f>>q;assert(f&&q>=7500000&&q<7600000);
 for(auto &x:alpha){f>>x;assert(f&&-WS/4<=x&&x<=WS/4);}
 for(auto &x:d){f>>x;assert(f&&-BW<=x&&x<=BW);}
 for(int j=0;j<4;j++){
  int n;f>>n;assert(f&&0<=n&&n<=30000000);
  for(int k=0;k<n;k++){
   int i;V v;f>>i;assert(f&&0<=i&&i<2102*32768);
   for(auto&z:v){f>>z;assert(f&&-VW<=z&&z<=VW);}
   assert(vec[j].emplace(i,v).second);
   if(j==2){assert(i>0&&i<=25136);dense4[i]=v;}
  }
 }
 int m=0;
 f>>m;assert(f);{
  assert(m>=0&&m<=2000000);
  for(int i=0;i<m;i++){
   int k;OV a={};f>>k;assert(f&&0<=k&&k<2102*32768);
   W h=hosts[k>>15];
   for(I&v:a){f>>v;assert(f&&-VW<=v&&v<=VW);}
   for(int p:aut6[h]){
    int x=lm(k&32767,p);assert(x>=(k&32767));
    OV b={};for(int j=0;j<15;j++)b[qp[p][j]]=a[j];
    int y=(k&~32767)|x;auto [it,made]=eqm.emplace(y,b);assert(made||it->second==b);
   }
  }
  int z=0;f>>z;assert(f);{assert(z==NMARK);for(auto &x:shift5){f>>x;assert(f&&-LC/2<=x&&x<=LC/2);}int nn13=0;f>>nn13;assert(f);{assert(nn13==N13);for(auto &v:shift13){f>>v;assert(f&&-LC/2<=v&&v<=LC/2);}
 for(int i=0;i<N13;i++)if(ids13[i]!=i)assert(shift13[i]==0);
 int nn3;f>>nn3;assert(f&&nn3==NMARK);
 for(int j=0;j<NMARK;j++){
  I ss=0;
  for(I &z:hats[j]){f>>z;assert(f&&-FH/4<=z&&z<=FH/4&&z%3==0);ss+=z*z;}
  hnorm[j]=ss;adjusted[j]=alpha[j]+(ss/3)*2;
 }
 string end;assert(!(f>>end));}}
 }
}
static inline I edot(int x,int y){
 auto a=eqm.find(x);if(a==eqm.end())return 0;
 auto b=eqm.find(y);if(b==eqm.end())return 0;
 I t=0;for(int k=0;k<15;k++)t+=a->second[k]*b->second[k];return t;

}
static I dot(int j,int a,int b){
 if(j==2){
   assert(a>0&&a<=25136&&b>0&&b<=25136);
   I s=0;for(int i=0;i<8;i++)s+=dense4[a][i]*dense4[b][i];return s;
 }
 auto x=vec[j].find(a); if(x==vec[j].end())return 0;
 auto y=vec[j].find(b); if(y==vec[j].end())return 0;
 I s=0;for(int i=0;i<8;i++)s+=x->second[i]*y->second[i];return s;
}
static int orbit(W h,int a){
 int z=a;for(int p:aut6[h])z=min(z,int(lm(a,p)));return (int(hi6[h])<<15)|z;
}
static void projection(){
 for(unsigned i=0;i<hosts.size();i++){
  W h=hosts[i];J g=0;
  for(int x=0;x<6;x++){
   int j=id6[h][x];I a=adjusted[j];g+=10*max(J(a)*q,J(a)*(q-Q))+J(32)*(Q/10)*hnorm[j];
  }
  for(int s=0;s<64;s++){
   int r=pop(s);if(r>4||r%2)continue;auto a=pts(s);
   for(int u=63^s;u;u=(u-1)&(63^s)){
    if(pop(u)!=(8-r)/2)continue;
    auto v=a,b=pts(u);v.insert(v.end(),b.begin(),b.end());int c=0,w=0,j=0,k=0;
    for(int i0=0;i0<int(v.size());i0++)for(int i1=i0+1;i1<int(v.size());i1++)for(int i2=i1+1;i2<int(v.size());i2++){
     int on=(h>>ip[v[i0]][v[i1]][v[i2]])&1;
     if(i2<r)c|=on<<j++;else w|=on<<k++;
    }
    int t=r==0?pop(w):r==2?lut2[w]:lut4[c][w];
    g+=J(r==2?1:4)*SCALE*dot(r/2,t,t);
   }
  }
  gain[i]=g;
 }
}
static I upper(U g,I b){
 J val=0;for(int i=0;i<7;i++){
  W z=_pext_u64(g,coredel[i]),h=canon[z];assert(h!=~0u);int a=orbit(h,lm(_pext_u64(g,linkdel[i]),cp[z]));
  val+=gain[hi6[h]]+J(60)*SCALE*(dot(3,a,a)+edot(a,a));
 }
 constexpr J div=J(420)*Q;
 assert(val>=0&&val/div<100*WS);
 return b+I((val+div-1)/div);
}
static J correction(U g){
 J total=0;
 for(auto&r:R6){
  W z=_pext_u64(g,r.core),h=canon[z];assert(h!=~0u);
  for(int i=0;i<6;i++)total+=J(5)*alpha[id6[z][i]]*(q-((g&r.edge[i])?Q:0));
  int a=orbit(h,lm(_pext_u64(g,r.ext[0]),cp[z])),b=orbit(h,lm(_pext_u64(g,r.ext[1]),cp[z]));
  int x=hi6[h]*32768+lm(_pext_u64(g,r.ext[0]),cp[z]),y=hi6[h]*32768+lm(_pext_u64(g,r.ext[1]),cp[z]);
  total+=J(30)*SCALE*(dot(3,a,b)+edot(x,y));
 }
 for(int j=0;j<3;j++)if(!vec[j].empty())for(auto&r:Groups[j]){
  U z=key(g,r,j);total+=J(j==0?24:j==1?3:4)*SCALE*dot(j,z>>15,z&32767);
 }
 return J(FH)*total+corr3(g);
}
static string str(J z){
 bool neg=z<0;if(neg)z=-z;string s;
 do{s+=char('0'+z%10);z/=10;}while(z);if(neg)s+='-';reverse(s.begin(),s.end());return s;
}
static Gram *G1,*G3,*G5;
static I rescale13(I z,I a,I b){
 if(!a&&!b)return z;
 J y=J(z)*(LC+a)*(LC+b);
 J w=y/(LC*LC)+(y>0&&y%(LC*LC)!=0);assert(INT64_MIN<w&&w<INT64_MAX);return I(w);
}
static void add13(I&x,J z){z+=x;assert(INT64_MIN<z&&z<INT64_MAX);x=I(z);}
static void accumulate64(I&x,J z){z+=x;assert(z>INT64_MIN&&z<INT64_MAX);x=I(z);}
static void blocks(U g,I*o){
 memset(o,0,36*sizeof(I));
 for(auto &v:p1){
  int a=_pext_u64(g,v.a[0])+8*_pext_u64(g,v.a[1]),b=_pext_u64(g,v.b[0])+8*_pext_u64(g,v.b[1]);
  add13(o[0],J(36)*rescale13(G1->val(0,a,b),shift13[ids13[a]],shift13[ids13[b]]));
 }
 for(auto &v:p3){
  int a=_pext_u64(g,v.a[0])+8*_pext_u64(g,v.a[1])+64*_pext_u64(g,v.a[2]);
  int b=_pext_u64(g,v.b[0])+8*_pext_u64(g,v.b[1])+64*_pext_u64(g,v.b[2]);
  int c=_pext_u64(g,v.c),i=G3->rt[c*512]/512;
  add13(o[1+i],J(4)*rescale13(G3->val(c,a,b),shift13[ids13[16+512*c+a]],shift13[ids13[16+512*c+b]]));
 }
 for(auto &v:p5){
  int c=_pext_u64(g,v.c),i=G5->rt[c*1024]/1024;
  assert(i<33);
  int u=_pext_u64(g,v.a[0]),w=_pext_u64(g,v.b[0]);I base=G5->val(c,u,w);
  I x=shift5[ids5[c][u]],y=shift5[ids5[c][w]];
  if(x||y){
   J num=J(base)*(LC+x)*(LC+y);J z=num/(LC*LC)+(num>0&&num%(LC*LC)!=0);assert(z>INT64_MIN&&z<INT64_MAX);
   J zz=J(o[3+i])+z;assert(zz>INT64_MIN&&zz<INT64_MAX);o[3+i]=I(zz);
  }else{J zz=J(o[3+i])+base;assert(zz>INT64_MIN&&zz<INT64_MAX);o[3+i]=I(zz);}
 }
}

const int N=6870284;
static vector<I>B7(N),U7(N);
static W* dict7;
static I loss[2102][64];
static int bm[V6]; static unsigned rot[720][64];static U ms[28];
static int tab(W h,int a){
 return (int(hi6[canon[h]])<<15)+lm(a,cp[h]);
}
static inline int key7(U g,int i){
 return dict7[tab(_pext_u64(g,keep6[i]),_pext_u64(g,keepL[i]))];
}
static void start(){
 vector<array<int,6>> perms;
 array<int,6> p={0,1,2,3,4,5};do perms.push_back(p);while(next_permutation(p.begin(),p.end()));
 for(int j=0;j<720;j++)for(int u=0;u<64;u++)for(int x=0;x<6;x++)if(u>>x&1)rot[j][u]|=1<<perms[j][x];
 for(unsigned i=0;i<hosts.size();i++){
  W h=hosts[i];for(int z=0;z<64;z++)for(int x=0;x<6;x++){
   I a=adjusted[id6[h][x]];
   loss[i][z]+=max(I(0),a*((z>>x&1)?1:-1));
  }
 }
 for(int u=0;u<V6;u++)if(canon[u]!=~0u)bm[u]=hi6[canon[u]];
 for(int i=0;i<28;i++)for(U m:R6[i].edge)ms[i]|=m;
}
static vector<A7> prepare(const string& source,const string& gram,I target){
 projection();start();G1=new Gram(gram,1,16,1,1);G3=new Gram(gram,3,512,2,2);G5=new Gram(gram,5,1024,1024,33);
 int fd=open("index.u32",O_RDONLY);assert(fd>=0);
 struct stat st;assert(!fstat(fd,&st)&&st.st_size==275513344);
 dict7=(W*)mmap(NULL,st.st_size,PROT_READ,MAP_SHARED,fd,0);assert(dict7!=MAP_FAILED);close(fd);
 vector<A7>A; int n=0;I mxt=INT64_MIN;I s[36];
 FILE *fp=fopen("project.bin","wb");assert(fp);
 for(int j=0;j<2102;j+=60){
  auto fn=source+"/"+to_string(j)+".bin";
  FILE*f=fopen(fn.c_str(),"rb");assert(f);
  Rec buffer[4096];while(size_t m=fread(buffer,sizeof(Rec),4096,f))for(size_t k=0;k<m;k++){
   Rec z=buffer[k];blocks(z.g,s);J t=0,r=0;
   for(int i=0;i<36;i++){t+=J(s[i])*d[i];r+=s[i];}
   z.s=0;
   J num=(r+(DEN/35)*pop(z.g))*BW+t;
   num*=1000; J b=num/DEN+(num>0&&num%DEN!=0);
   assert(b>-100*WS&&b<100*WS);z.s=I(b);mxt=max(mxt,z.s);
   I u=upper(z.g,z.s); B7[n]=z.s;U7[n]=u;
   if(u>=min(target,I(748000000000))){
    W h=_pext_u64(z.g,old6); unsigned l=_pext_u64(z.g,new6);
    assert(dict7[hi6[h]*32768+l]==(unsigned)n);
    if(u>=target)A.push_back({z.g,_pdep_u64(z.g,embed7),h,l,u});
    Rec a={z.g,u};assert(fwrite(&a,sizeof(Rec),1,fp)==1);
   }
   n++;
  }
  assert(!ferror(f));fclose(f);
 }
 assert(n==N);assert(!fclose(fp));
 cout<<"7 BASE MAX "<<mxt<<" count "<<A.size()<<" prep "<<(double)clock()/CLOCKS_PER_SEC<<endl;
 sort(A.begin(),A.end(),[](auto a,auto b){return a.s==b.s?a.gh<b.gh:a.s>b.s;});
 S=new I[2102*Z];for(int j=0;j<2102*Z;j++)S[j]=dict7[j]==~0u?BAD:U7[dict7[j]];
 return A;
}

static vector<V> vv;
static int *vID;
static void fastsetup(){
 assert(vec[0].empty()&&vec[1].empty());
 vv.push_back(V{});
 vID=new int[2102*32768]();
 for(auto&[k,v]:vec[3]){
  int j=vv.size();vv.push_back(v);
  W h=hosts[k>>15];int a=k&32767;
  assert(orbit(h,a)==k);
  for(int p:aut6[h]){
   int u=(k&~32767)|lm(a,p);
   assert(vID[u]==0||vID[u]==j);vID[u]=j;
  }
 }
}
static inline I dist8(const V&a,const V&b){
 I s=0;for(int i=0;i<8;i++){I d=a[i]-b[i];s+=d*d;}return s;
}
static I gaps;
static const J den=J(840)*Q*FH;
static J exactmax=-(J(1)<<120);static U exactg;
static long long violations,expanded,near8;static FILE *sampleFile;
static void grade(U G,I z,I target){
 // z = sum upper. Mark gap at each rooted edge exactly |alpha|/168 in ticks, no gap for best sign.
 I margin=(z-8*target)*21;
 for(int i=0;i<28;i++){
  W h=_pext_u64(G,R6[i].core);margin-=loss[bm[h]][rot[cp[h]][_pext_u64(G,ms[i])]];
  if(margin<0)return;
 }

 for(int i=0;i<28;i++){
   const auto&r=R6[i];W h=_pext_u64(G,r.core);int t=bm[h]<<15,p=cp[h];
   int u=vID[t|lm(_pext_u64(G,r.ext[0]),p)],v=vID[t|lm(_pext_u64(G,r.ext[1]),p)];
   if(u==v)continue;
   margin-=3*dist8(vv[u],vv[v])/20000;
   if(margin<0)return;
 }
 for(const auto&r:Groups[2]){
   U z=key(G,r,2);margin-=dist8(dense4[z>>15],dense4[z&32767])/25000;if(margin<0)return;
 }
 I b=0;for(int i=0;i<8;i++){int j=key7(G,i);assert(j>=0&&j<N);b+=B7[j];}
 J t=J(b-8LL*q*100000LL)*den+8*correction(G);
 #pragma omp critical(exact_grade)
 {
 expanded++;
 if(t>exactmax||(t==exactmax&&G<exactg))exactmax=t,exactg=G;
 if(t>=0)violations++;
 if(t>=-8*den*gaps){
  near8++;Rec r={G,(I)(t/(8*den))};assert(fwrite(&r,sizeof(r),1,sampleFile)==1);
 }
 }
}
int main(int argc,char**argv){
 assert(argc==6);init();cfg(argv[1]);gaps=atoll(argv[2]);assert(gaps>=0&&gaps<10000000000LL);
 I target=I(q)*100000-gaps,outside=target;
 fastsetup();auto A=prepare(argv[3],argv[4],target);int NA=A.size(),jlo=0,jhi=NA;
 sampleFile=fopen(argv[5],"wb");assert(sampleFile);
 assert(NA);
 I global=A[0].s;
 I minv=outside-(global-outside)/7;
 for(int h=0;h<2102;h++){
  auto &B=sec[h];const I*a=S+size_t(h)*Z;
  for(int l=0;l<Z;l++)if(a[l]>=minv)B.push_back(l);
  sort(B.begin(),B.end(),[a](uint16_t i,uint16_t j){return a[i]>a[j];});
 }
 vector<array<int,6>> perms;
 array<int,6> p={0,1,2,3,4,5};do perms.push_back(p);while(next_permutation(p.begin(),p.end()));
 int inv[720];
 for(int j=0;j<720;j++){
   auto&a=perms[j];for(int i=0;i<6;i++)p[a[i]]=i;
   inv[j]=lower_bound(perms.begin(),perms.end(),p)-perms.begin();
   assert(inv[j]<720&&perms[inv[j]]==p);
   for(int i=0;i<15;i++)assert(lm(lm(1u<<i,j),inv[j])==(1u<<i));
 }
 U free6[7]={},add[7][64];
 for(int x=0;x<7;x++){
   for(int i=0;i<7;i++)if(i!=x)free6[x]|=E8(i,x,7);
   assert(pop(free6[x])==6&&(free6[x]|keepL[x])==(link7|face6));
   for(int r=0;r<64;r++)add[x][r]=_pdep_u64(r,free6[x]);
 }

 // For a fixed six-point core and a distinguished old vertex, maximise
 // over the five still undetermined link bits incident to that vertex.
 unsigned star[6]={};int bit=0;
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){
   star[i]|=1<<bit;star[j]|=1<<bit;bit++;
 }
 vector<I> vmax(2102*6*1024,BAD);
 for(int h=0;h<2102;h++){
  const I*row=S+size_t(h)*Z;
  for(int p=0;p<6;p++){
    I*r=vmax.data()+(h*6+p)*1024;
    for(unsigned b=0;b<32768;b++){
      I&d=r[_pext_u32(b,32767^star[p])];d=max(d,row[b]);
    }
  }
 }
 long long pair=0,visit=0,picked=0;
I best=-1;U bx=0;
 printf("8 FRONT %d lo %d hi %d cutoff %" PRId64 " global %" PRId64 "\n",NA,jlo,jhi,outside,global);fflush(stdout);
 for(int low=jlo,high;low<jhi;low=high){
  high=min(jhi,low+(low<500?50:low<4000?500:2000));
  #pragma omp parallel reduction(+:pair,visit,picked)
  {
   I local_best=-1;U local_bx=0;
   #pragma omp for schedule(dynamic,1)
   for(int j=low;j<high;j++){
  auto [h7,g0,h,l,u]=A[j];assert(u>=outside);I floor=outside-(u-outside)/7;
  for(int x=0;x<7;x++){
    W z=_pext_u64(g0,keep6[x]);assert(canon[z]!=~0u);
    int ht=hi6[canon[z]],perm=inv[cp[z]];
    struct Fix{int p;unsigned m;I*f;};
    Fix lims[7]={};
    for(int i=0;i<7;i++)if(i!=x){
       W c=_pext_u64(g0,keep6[i]);int h2=hi6[canon[c]],p2=cp[c];
       int a=perms[p2][x-(x>i)];assert(lm(_pext_u64(free6[x],keepL[i]),p2)==star[a]);
       lims[i]={p2,32767^star[a],vmax.data()+(h2*6+a)*1024};
    }
    auto &B=sec[ht];const I* row=S+size_t(ht)*Z;
    for(unsigned b:B){
     I v=row[b];if(v>u)continue;if(v<floor)break;
     pair++;I lim=8*target-u-v;
     U g=g0|_pdep_u64(lm(b,perm),keepL[x]);assert(look(g,x)==v);
     I left=6*v-lim;
     for(int i=0;i<7;i++)if(i!=x){
       auto &v0=lims[i];auto l0=lm(_pext_u64(g,keepL[i]),v0.p);
       I m=v0.f[_pext_u32(l0,v0.m)];if(m==BAD){left=-1;break;}
       left-=max(I(0),v-m);if(left<0)break;
     }
     if(left<0)continue;
     for(int r=0;r<64;r++){
      U G=g|add[x][r];I sum=0;bool ok=true;visit++;
      for(int i=0,left=5;i<7;i++)if(i!=x){
        I w=look(G,i);
        if(w==BAD||w>v||(i<x&&w==v)){ok=false;break;}
        sum+=w;
        if(sum+left*v<lim){ok=false;break;}left--;
      }
      if(!ok)continue;
      assert(sum>=lim);sum+=u+v;
      if(sum>local_best||(sum==local_best&&G<local_bx)){local_best=sum;local_bx=G;}
      grade(G,sum,target);picked++;
     }
    }
  }
   }
   #pragma omp critical(max_projection)
   {
    if(local_best>best||(local_best==best&&local_bx<bx)){best=local_best;bx=local_bx;}
   }
  }
  cout<<"VERIFIED prefix "<<jlo<<" "<<high<<" "<<NA<<" max "<<str(exactmax)<<" mask "<<exactg<<" expanded "<<expanded<<" near "<<near8<<" violations "<<violations<<" pairs "<<pair<<" visit "<<visit<<" picked "<<picked<<endl;
 }
 assert(!fclose(sampleFile));
 printf("8 BASE PASS lo %d hi %d pairs %lld visit %lld picked %lld max %" PRId64 " mask %" PRIu64 "\n",jlo,jhi,pair,visit,picked,best,bx);
  cout<<"EXACT max "<<str(exactmax)<<" / "<<str(8*den*WS)<<" mask "<<exactg<<" expanded "<<expanded<<" near "<<near8<<" violations "<<violations<<" runtime "<<double(clock())/CLOCKS_PER_SEC<<endl;
assert(near8>0&&violations==0&&exactmax<0);
}
