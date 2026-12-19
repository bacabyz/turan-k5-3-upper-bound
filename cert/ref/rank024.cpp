#include<bits/stdc++.h>
#define SKIP_LIFT_MAIN
#include "lift8.cpp"
using SS=uint32_t;
struct RC{U core,ext[2]; uint16_t lo[2][256],hi[2][256];};
array<vector<RC>,3> Groups;
static SS lut4[16][65536],lut2[1024];
vector<int> pts(int mask){vector<int>r;for(int i=0;i<8;i++)if(mask>>i&1)r.push_back(i);return r;}
void setup_small(){
 init8();
 int ix[6][6][6]={},pos[6][6][6]={};
 for(int r:{2,4}){
  const int n=(8+r)/2;
  int d0=0,d1=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++){
   int i0=k<r?d0++:d1++;array<int,3> z={i,j,k};
   do{if(k<r)ix[z[0]][z[1]][z[2]]=i0;else pos[z[0]][z[1]][z[2]]=i0;}while(next_permutation(z.begin(),z.end()));
  }
  int u=1<<d0,v=1<<d1;
  vector<array<int,6>> P;array<int,6> p={0,1,2,3,4,5};
  do{
   bool ok=true;for(int i=0;i<r;i++)ok&=p[i]<r;
   if(ok)P.push_back(p);
  }while(next_permutation(p.begin(),p.begin()+n));
  vector<int> cc(P.size()*u);vector<int> fc(P.size()*v);
  for(int i=0;i<(int)P.size();i++){
   auto&p=P[i];vector<int> a,b;int l=0;
   for(int j=0;j<n;j++)for(int k=j+1;k<n;k++)for(int l=k+1;l<n;l++){
    if(l<r)a.push_back(ix[p[j]][p[k]][p[l]]);
    else b.push_back(pos[p[j]][p[k]][p[l]]);
   }
   for(int j=1;j<u;j++)cc[i*u+j]=cc[i*u+(j&(j-1))]|1<<a[__builtin_ctz(j)];
   for(int j=1;j<v;j++)fc[i*v+j]=fc[i*v+(j&(j-1))]|1<<b[__builtin_ctz(j)];
  }
  int z=0;
  for(int a=0;a<u;a++)for(int b=0;b<v;b++){
   SS &x=r==2?lut2[b]:lut4[a][b];
   if(x)continue;
   // Loop is in lex order of (core,ext); first entry encountered is canonical.
   ++z;
   for(unsigned i=0;i<P.size();i++){
    SS &w=r==2?lut2[fc[i*v+b]]:lut4[cc[i*u+a]][fc[i*v+b]];
    assert(!w||w==SS(z));w=z;
   }
  }
  assert(z==(r==2?148:25136));
 }
 for(int a=0;a<256;a++){
  int r=pop(a);if(r>4||r%2)continue;
  auto old=pts(a);int rem=255^a;
  for(int b=rem;b;b=(b-1)&rem)if(b<(rem^b)&&2*pop(b)==8-r){
   RC R={};
   for(int x:old)for(int y:old)if(x<y)for(int z:old)if(y<z)R.core|=E8(x,y,z);
   auto make=[&](int m){U z=0;auto y=pts(m);
    for(int i:y){
     for(int j:old)for(int k:old)if(j<k)z|=E8(i,j,k);
     for(int j:y)if(i<j){
      for(int k:old)z|=E8(i,j,k);
      for(int k:y)if(j<k)z|=E8(i,j,k);
     }
    }
    return z;
   };
   R.ext[0]=make(b);R.ext[1]=make(rem^b);
   if(r){
    for(int j=0;j<2;j++){
     auto v=old;auto add=pts(j?rem^b:b);v.insert(v.end(),add.begin(),add.end());
     vector<int> dest(pop(R.ext[j]),-1);int l=0;
     for(int i=0;i<(int)v.size();i++)for(int k=i+1;k<(int)v.size();k++)for(int m=k+1;m<(int)v.size();m++)
      if(m>=r){
       U bit=E8(v[i],v[k],v[m]);assert(R.ext[j]&bit);
       int q=pop(R.ext[j]&(bit-1));dest[q]=l++;
      }
     assert(l==(r==2?10:16));
     for(int x=1;x<256;x++){
      int b=__builtin_ctz(x);
      R.lo[j][x]=R.lo[j][x&(x-1)]|1<<dest[b];
      R.hi[j][x]=R.hi[j][x&(x-1)]|(b+8<l?1<<dest[b+8]:0);
     }
    }
   }
   Groups[r/2].push_back(R);
  }
 }
 assert(Groups[0].size()==35&&Groups[1].size()==280&&Groups[2].size()==210);
}
static U key(U g,const RC&r,int j){
 int a=_pext_u64(g,r.ext[0]),b=_pext_u64(g,r.ext[1]);
 if(!j)a=__builtin_popcount(a),b=__builtin_popcount(b);
 if(j){a=r.lo[0][a&255]|r.hi[0][a>>8];b=r.lo[1][b&255]|r.hi[1][b>>8];}
 if(j==1)a=lut2[a],b=lut2[b];
 if(j==2){int c=_pext_u64(g,r.core);a=lut4[c][a];b=lut4[c][b];}
 if(a>b)swap(a,b);
 return (a<<15)|b;
}
#ifndef SKIP_024_MAIN
int main(int argc,char**argv){
 assert(argc==4);setup_small();
 FILE*f=fopen(argv[1],"rb"),*o=fopen(argv[2],"wb");assert(f&&o);int j=atoi(argv[3]);assert(j>=0&&j<3);
 Rec z;long long n=0;
 while(fread(&z,sizeof(z),1,f)==1){
  SS m[280];int k=0;
  for(auto&r:Groups[j])m[k++]=key(z.g,r,j);
  assert(fwrite(m,4,k,o)==size_t(k));n++;
 }
 assert(!ferror(f));fclose(f);assert(!fclose(o));cout<<"RANK024 "<<j<<" n "<<n<<endl;
}
#endif
