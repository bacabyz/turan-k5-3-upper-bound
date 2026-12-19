// Standalone check of the eight-host score, independent indexing and raw vectors.
// For the current certificate only: r=0 and r=2 additive vectors empty.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
#include <unordered_map>
#include <string>
#include <numeric>
#include <set>
using namespace std;
using I=int64_t;using U=uint64_t;using Z=__int128_t;
using Points=vector<int>;
using A6=array<int,6>;
using V8=array<int,8>;using VF=array<int,3>;using V15=array<int,15>;
constexpr int N=10569,C=10000000,LF=1000000;constexpr I S=1000000000000LL;
int q;
array<I,N> alpha;array<int,36> bmult;unordered_map<int,V8> sq[4];unordered_map<int,V15> ordered;
using V6=array<int,6>;
V6 extras4[25137];
array<V8,N> extras5;
array<int,N> shift5;array<int,1040> shift13;array<VF,N> f3;
template<typename T>void read(ifstream&f,T&v){f.read((char*)&v,sizeof(T));assert(f);}
void coeffs(const char*file){
 ifstream f(file); f>>q;assert(7500000<=q&&q<7600000);
 for(I&x:alpha){f>>x;assert(abs(x)<=S/4);}
 for(int&x:bmult){f>>x;assert(-1000000000<=x&&x<=1000000000);x+=1000000000;}
 int m,k;
 for(int r=0;r<4;r++){
  f>>m;assert(m>=0&&(r>=2||!m));
  while(m--){f>>k;V8 v;for(int&x:v){f>>x;assert(abs(x)<=100000000);}
    assert(sq[r].emplace(k,v).second);}
 }
 f>>m;while(m--){f>>k;V15 v;for(int&x:v){f>>x;assert(abs(x)<=100000000);}
 assert(ordered.emplace(k,v).second);}
 f>>m;assert(m==N);for(int&x:shift5){f>>x;assert(abs(x)<=C/2);x+=C;}
 f>>m;assert(m==1040);for(int&x:shift13){f>>x;assert(abs(x)<=C/2);x+=C;}
 f>>m;assert(m==N);for(auto&u:f3)for(int&x:u){f>>x;assert(abs(x)<=LF/4&&x%3==0);}
 assert(f);f>>ws;
 if(!f.eof()){
   int last=0;f>>m;assert(f && 0<=m && m<=25136);
   while(m--){
    f>>k;assert(f && last<k && k<=25136);last=k;
    for(int&x:extras4[k]){f>>x;assert(f && abs(x)<=100000000);}
   }
   f>>ws;
 }
 if(!f.eof()){
   f>>m;assert(f&&m==N);
   for(auto&v:extras5)for(int&x:v){f>>x;assert(f&&abs(x)<=(1<<24));}
   f>>ws;
 }
 assert(f.eof());
}
string out(Z x){if(x<0)return "-"+out(-x); if(x<10)return string(1,char('0'+x));return out(x/10)+char('0'+x%10);}
Z ceildiv(Z a,Z b){assert(b>0);return a/b+(a%b>0);}
int ix[9][8][8][8],pair6[6][6];
void initix(){
 for(int n=3;n<=8;n++){
  int t=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++,t++){
    array<int,3> z={i,j,k};do{ix[n][z[0]][z[1]][z[2]]=t;}while(next_permutation(z.begin(),z.end()));
  }
 }
 int k=0;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)pair6[i][j]=pair6[j][i]=k++;
}
int e(U G,int n,int a,int b,int c){return int((G>>ix[n][a][b][c])&1);}
template<typename T>U pull(U G,int n,const T&p){
 U t=0;int k=0,m=p.size();
 for(int i=0;i<m;i++)for(int j=i+1;j<m;j++)for(int l=j+1;l<m;l++)t|=U(e(G,n,p[i],p[j],p[l]))<<k++;
 return t;
}
template<typename T>int link(U G,int n,const T&p,int x){
 int t=0,k=0,m=p.size();
 for(int i=0;i<m;i++)for(int j=i+1;j<m;j++)t|=e(G,n,p[i],p[j],x)<<k++;
 return t;
}
Points rest(int n,int u,int v=-1,int w=-1){
 Points p;for(int i=0;i<n;i++)if(i!=u&&i!=v&&i!=w)p.push_back(i);return p;
}
struct Six{int id=-1;A6 perm{},mark{};};
Six six[1<<20];
vector<vector<A6>> aut;
int markcount=0;
void init6(){
 A6 P={0,1,2,3,4,5};
 for(int h=0;h<(1<<20);h++){
  if(six[h].id>=0)continue;
  bool bad=false;for(int k=0;k<6;k++)if(pull(h,6,rest(6,k))==1023){bad=true;break;}
  if(bad)continue;
  int id=aut.size();aut.emplace_back();
  do{
   int m=pull(h,6,P);auto&u=six[m];assert(m>=h);if(m==h)aut.back().push_back(P);
   u.id=id;u.perm=P;
  }while(next_permutation(P.begin(),P.end()));
  A6 keys={};
  for(int i=0;i<6;i++){int a=i;for(auto&p:aut.back())a=min(a,p[i]);keys[i]=(a<i?keys[a]:markcount++);}
  do{ auto&u=six[pull(h,6,P)];for(int i=0;i<6;i++)u.mark[i]=keys[P[i]]; }while(next_permutation(P.begin(),P.end()));
 }
 assert(aut.size()==2102&&markcount==N);
}
struct Raw{int dim,block;map<int,vector<int>> rows;};
Raw raw[6][1024];
int transform3(int v,int a,int b,int c,int s){
 array<int,3> p={a,b,c};
 int out=0;
 for(int i=0;i<3;i++){
   out|=(v>>(6+i)&1)<<(6+p[i]);
   for(int j=0;j<2;j++)out|=(v>>(3*j+2-i)&1)<<(3*(j^s)+2-p[i]);
 }
 return out;
}
int mul3[1024];
void loadraw(const char*file){
 ifstream f(file,ios::binary);
 for(int idx=0;idx<36;idx++){
   int r,h,m,d;read(f,r);read(f,h);read(f,m);read(f,d);
   assert(r==1||r==3||r==5);auto &A=raw[r][h];A.dim=d;
   A.block=(r==1?0:(r==3?idx-32:idx+3));
   vector<int> vv(m);for(int&x:vv)read(f,x);
   for(int x:vv){
    vector<int>w(d);for(int&k:w)read(f,k);
    if(r==5)A.rows[x]=w;
    if(r==3){A.rows[x]=w;A.rows[transform3(x,0,1,2,1)]=w;}
    if(r==1)for(int z=0;z<16;z++)if((z&8)==(x&8)&&popcount(unsigned(z&7))==popcount(unsigned(x&7)))A.rows[z]=w;
   }
 }
 for(int x=0;x<1024;x++){
  array<int,3> p={0,1,2};int b=512;
  do{for(int s=0;s<2;s++)b=min(b,transform3(x&511,p[0],p[1],p[2],s));}while(next_permutation(p.begin(),p.end()));
  mul3[x]=shift13[16+(x&512)+b];
 }
}
Z dot(const vector<int>&u,const vector<int>&v){
 assert(u.size()==v.size());Z z=0;for(unsigned j=0;j<u.size();j++)z+=I(u[j])*v[j];return z;
}
Z score7(U G){
 Z X=0;
 // One root. Decompositions are unordered; each contributes 72 ordered permutations.
 for(int r=0;r<7;r++)for(int mask=0;mask<128;mask++){
  if(mask&(1<<r)||popcount((unsigned)mask)!=3)continue;
  Points u,v;
  for(int i=0;i<7;i++)if(i!=r)((mask>>i&1)?u:v).push_back(i);
  if(u[0]>v[0])continue;
  auto key=[&](Points&a){return link(G,7,a,r)+int(8*pull(G,7,a));};
  int i=key(u),j=key(v);auto&g=raw[1][0];
  auto get=[&](int t){return shift13[(t&8)+(1<<popcount(unsigned(t&7)))-1];};
  X+=72*ceildiv(dot(g.rows.at(i),g.rows.at(j))*get(i)*get(j),I(C)*C)*bmult[0];
 }
 // Three roots. Sum over six root permutations before rounding.
 for(int r=0;r<7;r++)for(int s=r+1;s<7;s++)for(int t=s+1;t<7;t++){
   int h=e(G,7,r,s,t);auto&g=raw[3][h];auto a=rest(7,r,s,t);
   for(int j=1;j<=3;j++){
    int u=a[0],v=a[j],x=a[j%3+1],y=a[(j+1)%3+1];
    array<int,3> roots={r,s,t};Z z=0;int ma=0,mb=0;
    do{
      auto key=[&](int l,int m){
        int q=link(G,7,roots,l)+8*link(G,7,roots,m);
        for(int i=0;i<3;i++)q+=e(G,7,roots[i],l,m)<<(6+i);
        return q;
      };
      int i0=key(u,v),j0=key(x,y);z+=dot(g.rows.at(i0),g.rows.at(j0));
      ma=mul3[512*h+i0];mb=mul3[512*h+j0];
    }while(next_permutation(roots.begin(),roots.end()));
    X+=8*ceildiv(z*ma*mb,I(C)*C)*bmult[g.block];
   }
 }
 // Five roots. Keep only matching labeled root codes and sum all their raw dot products.
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
  auto a=rest(7,i,j);Z z=0;int block=-1;
  do{
   int h=pull(G,7,a);auto &g=raw[5][h]; if(!g.dim)continue;
   if(block!=-1)assert(block==g.block);block=g.block;
   z+=dot(g.rows.at(link(G,7,a,i)),g.rows.at(link(G,7,a,j)));
  }while(next_permutation(a.begin(),a.end()));
  assert(block!=-1);
  int x=six[pull(G,7,rest(7,i))].mark[j-1],y=six[pull(G,7,rest(7,j))].mark[i];
  X+=2*ceildiv(z*shift5[x]*shift5[y],I(C)*C)*bmult[block];
  for(int d=0;d<8;d++)X+=Z(240)*1000000000*extras5[x][d]*extras5[y][d];
 }
 const Z D=Z(5040)<<48;
 return ceildiv((X+Z(popcount(G))*(D/35)*1000000000)*1000,D);
}
int key4lut[1<<20];
array<unsigned char,6> pack4[1<<20];
int j4[4][4];
void init4(){
 // The code for the 4-root flag concatenates the core (high) and remaining 16 bits.
 int ct=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)j4[i][j]=j4[j][i]=ct++;
 for(int i=0;i<(1<<20);i++){
   key4lut[i]=i;
   iota(pack4[i].begin(),pack4[i].end(),0);
 }
 vector<array<int,3>> ext;
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=max(j+1,4);k<6;k++)ext.push_back({i,j,k});
 assert(ext.size()==16);
 Points p={0,1,2,3,4,5};
 do{
  for(int sw=0;sw<2;sw++){
   swap(p[4],p[5]);
   array<unsigned char,6> mp;
   for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)mp[j4[i][j]]=j4[p[i]][p[j]];
   int a[16];for(int h=0;h<16;h++)a[h]=pull(h,4,Points(p.begin(),p.begin()+4));
   int bm[16]={};for(int i=0;i<16;i++){
    auto x=ext[i];for(int &t:x)t=p[t];sort(x.begin(),x.end());
    bm[i]=int(find(ext.begin(),ext.end(),x)-ext.begin());assert(0<=bm[i]&&bm[i]<16);
   }
   for(int k=0;k<65536;k++){
    int y=0;for(int i=0;i<16;i++)y|=(k>>bm[i]&1)<<i;
    for(int h=0;h<16;h++){
      int actual=k+(h<<16),canonical=y+(a[h]<<16);
      if(canonical<key4lut[actual]){
        key4lut[actual]=canonical;
        pack4[actual]=mp;
      }
    }
   }
  }
 }while(next_permutation(p.begin(),p.begin()+4));
 int c=0;
 for(int i=0;i<(1<<20);i++)if(i==key4lut[i])key4lut[i]=++c;else key4lut[i]=key4lut[key4lut[i]];
 assert(c==25136);
}
int flag4(U G,const Points&c,int a,int b){
 int y=0,k=0;auto p=c;p.push_back(a);p.push_back(b);
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int l=max(j+1,4);l<6;l++)y+=e(G,8,p[i],p[j],p[l])<<k++;
 return y+int(pull(G,8,c)<<16);
}
template<typename T>Z dotarr(const T&x,const T&y){
 Z s=0;for(int j=0;j<int(x.size());j++)s+=I(x[j])*y[j];return s;
}
Z dot8(int j,int x,int y){
 if(!sq[j].count(x)||!sq[j].count(y))return 0;
 return dotarr(sq[j].at(x),sq[j].at(y));
}
struct Link{int key;V15 vec;};
Link flagged(const Six&h,int t){
 int best=32768;V15 v{};
 for(auto&p:aut[h.id]){
  int l=0;A6 perm;for(int i=0;i<6;i++)perm[i]=p[h.perm[i]];
  int k=0;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)l+=((t>>k++)&1)<<pair6[perm[i]][perm[j]];
  if(l>=best)continue;
  best=l;k=0;
  auto z=ordered.find((h.id<<15)+l);
  for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)v[k++]=(z==ordered.end()?0:z->second[pair6[perm[i]][perm[j]]]);
 }
 return {(h.id<<15)+best,v};
}
map<U,Z> scores;map<int,Z> canonical7;
Z cached(U G){
 if(scores.count(G))return scores.at(G);
 // A flagged six-subgraph plus a link to the seventh point determines the seven host up to isomorphism.
 auto a=rest(7,6);auto &h=six[pull(G,7,a)];assert(h.id>=0);
 int key=flagged(h,link(G,7,a,6)).key;
 if(!canonical7.count(key))canonical7.emplace(key,score7(G));
 return scores[G]=canonical7.at(key);
}
const Z DEN=Z(6720)*C*LF; // units of 1e-12
Z score8(U G){
 assert(G<(U(1)<<56));
 Z s=-Z(q)*100000*DEN;
 for(int i=0;i<8;i++)s+=cached(pull(G,8,rest(8,i)))*(DEN/8);
 array<array<VF,3>,56> triples;array<int,56> cnt={};
 for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){
  auto r=rest(8,i,j);auto &h=six[pull(G,8,r)];assert(h.id>=0);
  Link u=flagged(h,link(G,8,r,i)),v=flagged(h,link(G,8,r,j));
  s+=(dot8(3,u.key,v.key)+dotarr(u.vec,v.vec))*(DEN/(28*10000));
  for(int k=0;k<6;k++){
   int b=ix[8][r[k]][i][j],z=h.mark[k];assert(cnt[b]<3);triples[b][cnt[b]++]=f3[z];
   s+=Z(alpha[z])*(q-C*int(G>>b&1))*(DEN/(168*C));
  }
 }
 for(int i=0;i<56;i++){
   assert(cnt[i]==3);
   for(int j=0;j<3;j++){
    Z x=triples[i][0][j],y=triples[i][1][j],z=triples[i][2][j];
    s+=40*(q-C*int(G>>i&1))*((x*y+y*z+z*x)*LF+x*y*z);
   }
 }
 for(int mask=0;mask<256;mask++)if(popcount((unsigned)mask)==4){
  Points c,a;for(int i=0;i<8;i++)((mask>>i&1)?c:a).push_back(i);
  for(int j=1;j<=3;j++){
   int u=flag4(G,c,a[0],a[j]),v=flag4(G,c,a[j%3+1],a[(j+1)%3+1]);
   V6 x{},y{};
   int ux=key4lut[u],vy=key4lut[v];
   for(int p=0;p<6;p++){x[pack4[u][p]]=extras4[ux][p];y[pack4[v][p]]=extras4[vy][p];}
   s+=(dot8(2,ux,vy)+dotarr(x,y))*(DEN/(210*10000));
  }
 }
 return s;
}
int main(int argc,char**argv){
 assert(argc==4);coeffs(argv[1]);loadraw(argv[2]);initix();init6();init4();
 cout<<"FRESH direct audit raw squares 36, six roots "<<aut.size()<<", marks "<<markcount<<", four-root keys 25136"<<endl;
 ifstream f(argv[3],ios::binary);U G;I r;int m=0;Z peak=-(Z(1)<<120);U winner=0;
 while(f.read((char*)&G,sizeof(G))){
  read(f,r);Z t=score8(G);m++;
  if(t/DEN!=r)cerr<<"Mismatch "<<G<<" computed "<<out(t)<<" divided "<<out(t/DEN)<<" given "<<r<<endl;
  assert(t/DEN==r&&t<0);
  if(t>peak||(t==peak&&G<winner))peak=t,winner=G;
  if(m%1000==0)cout<<"CHECKED near "<<m<<", distinct labelled seven hosts so far "<<scores.size()<<endl;
 }
 assert(f.eof()&&!f.gcount()&&m>0);
 cout<<"ALL NEAR EXACT MATCH "<<m<<" count7 "<<scores.size()<<" checked rooted seven keys "<<canonical7.size()<<endl;
 cout<<"EXACT max "<<out(peak)<<" / "<<out(DEN*S)<<" mask "<<winner<<endl;
}
