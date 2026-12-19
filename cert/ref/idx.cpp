#include <bits/stdc++.h>
#define SKIP_LIFT_MAIN
#include "lift8.cpp"
int main(int argc,char **argv){
 assert(argc==3);setup();init8();for(size_t j=0;j<hosts.size();j++)hi6[hosts[j]]=j;
 vector<W> A(hosts.size()*32768,~0u),T(32768);
 string s=argv[1];W n=0;long long total=0;
 for(int j=0;j<2102;j+=60){
  auto fn=s+"/"+to_string(j)+".bin";FILE*f=fopen(fn.c_str(),"rb");assert(f);Rec row;
  while(fread(&row,sizeof(row),1,f)){
   U g=row.g;W h=_pext_u64(g,old6);unsigned r=_pext_u64(g,new6);assert(canon[h]==h&&canonical(h,r,g));
   W &v=A[(size_t(hi6[h])<<15)+r];assert(v==~0u);v=n++;
  }
  assert(!ferror(f));fclose(f);
 }
 assert(n==6870284);
 FILE*o=fopen(argv[2],"wb");assert(o);
 for(size_t j=0;j<hosts.size();j++){
  fill(T.begin(),T.end(),~0u);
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
   W x=A[(size_t(hi6[i])<<15)+k];assert(x!=~0u);T[r]=x;total++;
  }
  assert(fwrite(T.data(),sizeof(W),T.size(),o)==T.size());
 }
 assert(total==67892491);assert(!fclose(o));cout<<"CLASSMAP "<<n<<" "<<total<<endl;
}
