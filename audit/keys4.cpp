#include "copy.cpp"
// Additional checks on top of original initialization only; does NOT execute the exhaustive verifier.
int main(int argc,char**argv){
 assert(argc==2);init();cfg(argv[1]);start();fastsetup();
 // Independent r=1/3 flag relabels by literal triple lists.
 for(int r:{1,3}){
    const vector<array<int,3>> L=r==1?
      vector<array<int,3>>{{0,1,2},{0,1,3},{0,2,3},{1,2,3}}:
      vector<array<int,3>>{{0,1,3},{0,2,3},{1,2,3},{0,1,4},{0,2,4},{1,2,4},
                            {0,3,4},{1,3,4},{2,3,4},{0,1,2}};
    int n=r==1?4:5;vector<int> perm(n);iota(perm.begin(),perm.end(),0);
    int H=1<<L.size(),off=r==1?0:16;
    vector<int> lo(H,H);int kept=0;
    do{
      if(*max_element(perm.begin(),perm.begin()+r)>=r)continue;
      kept++; vector<int> dst;
      for(auto e:L){
        for(auto &x:e)x=perm[x];
        sort(e.begin(),e.end());
        auto i=find(L.begin(),L.end(),e);assert(i!=L.end());dst.push_back(i-L.begin());
      }
      for(int g=0;g<H;g++){
        int out=0;
        for(int j=0;j<(int)dst.size();j++)if((g>>j)&1)out|=1<<dst[j];
        lo[g]=min(lo[g],out);
      }
    }while(next_permutation(perm.begin(),perm.end()));
    assert(kept==(r==1?6:12));
    for(int k=0;k<H;k++)assert(ids13[off+k]==off+lo[k]);
    cout<<"SHIFT "<<r<<" ROOT: RAW "<<H<<" ALL TRANSPORTS "<<kept*H<<" PASS"<<endl;
 }
 size_t tested=0;
 for(I a:shift13)for(I b:shift13)for(I z:{-99887766554433221LL,-56LL,0LL,56LL,99887766554433221LL}){
    I w=rescale13(z,a,b);J u=J(z)*(LC+a)*(LC+b);
    assert((J(w)-1)*LC*LC<u&&u<=J(w)*LC*LC);tested++;
 }
 cout<<"SIGNED UPPER ROUNDING PROBES "<<tested<<" PASS"<<endl;
 vector<array<int,6>> perms;
 array<int,6> p={0,1,2,3,4,5};
 do perms.push_back(p);while(next_permutation(p.begin(),p.end()));
 auto pos=[](int a,int b,int c){
    int x[3]={a,b,c};sort(x,x+3);int k=0;
    for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int z=j+1;z<6;z++,k++)
      if(x[0]==i&&x[1]==j&&x[2]==z)return k;
    abort();
 };
 auto pair=[](int a,int b){
    if(a>b)swap(a,b);
    return (11-a)*a/2+b-a-1;
 };
 for(int k=0;k<720;k++){
   auto &p=perms[k];
   for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){
     assert(lm(1<<pair(i,j),k)==(1u<<pair(p[i],p[j])));
     for(int l=j+1;l<6;l++) assert(tp[k][pos(i,j,l)]==pos(p[i],p[j],p[l]));
   }
 }
 // Relabel each possible marked position to the last position.  Six
 // independent probes verify agreement of IDs recovered from marked
 // six-graphs and from a 5+1 split. Also test the five generators of S6.
 size_t labels=0;
 for(unsigned g=0;g<V6;g++)if(canon[g]!=~0u){
   ++labels;unsigned moved=0;
   for(int a=0;a<20;a++)if(g>>a&1)moved|=1u<<tp[cp[g]][a];
   assert(moved==canon[g]);
   for(int i=0;i<6;i++){
    int c=0,t=0,l=0,e=0;
    for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int d=b+1;d<6;d++,e++){
      if(i==a||i==b||i==d)continue;
      c|=((g>>e)&1)<<t++;
    }
    t=0;
    for(int a=0;a<6;a++)if(a!=i)for(int b=a+1;b<6;b++)if(b!=i)
      l|=((g>>ip[a][b][i])&1)<<t++;
    assert(ids5[c][l]==id6[g][i]);
   }
   for(int i=0;i<5;i++){
    array<int,6> t={0,1,2,3,4,5};swap(t[i],t[i+1]);
    int k=lower_bound(perms.begin(),perms.end(),t)-perms.begin();
    unsigned h=TL[k][g&1023]|TH[k][g>>10];assert(canon[h]==canon[g]);
    for(int z=0;z<6;z++)assert(id6[g][z]==id6[h][t[z]]);
   }
 }
 assert(labels==1042642);
 cout<<"LABELS "<<labels<<" MARKED SPLITS "<<6*labels<<" adjacent generators PASS"<<endl;
 // Verify equivariance on all populated vector keys including their stabilizers.
 size_t oriented=0;
 for(auto &[k,v]:eqm){
    W h=hosts[k>>15]; auto x=k&32767;
    for(int a:aut6[h]){
      int key=(k&~32767)|lm(x,a);
      assert(eqm.count(key));
      for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)
          assert(v[pair(i,j)]==eqm.at(key)[pair(perms[a][i],perms[a][j])]);
      oriented++;
    }
 }
 cout<<"ORIENTED KEYS "<<eqm.size()<<" TRANSPORTS "<<oriented<<" PASS"<<endl;
 I lowest=INT64_MAX,highest=INT64_MIN;int hLo=-1,hHi=-1;
 for(unsigned i=0;i<hosts.size();i++){
   W h=hosts[i];I total=0;
   for(int j=0;j<6;j++)total+=alpha[id6[h][j]];
   if(total<lowest)lowest=total,hLo=i;
   if(total>highest)highest=total,hHi=i;
   for(int z=0;z<64;z++){
     I sum=0;
     for(int j=0;j<6;j++){
        I v=adjusted[id6[h][j]];
        J orig=max(J(v)*q,J(v)*(q-Q));
        J newcost=J(v)*(q-Q*((z>>j)&1));
        assert((orig-newcost)%Q==0);
        sum+=I((orig-newcost)/Q);
     }
     assert(sum==loss[i][z]);
   }
 }
 cout<<"MARKSUM MIN "<<lowest<<" host "<<hLo<<" mask "<<hosts[hLo]<<" MAX "<<highest<<" host "<<hHi<<" mask "<<hosts[hHi]<<endl;
 for(int x=0;x<28;x++){
   auto &r=R6[x];
   assert(pop(ms[x])==6);
   for(int j=0;j<6;j++)assert(_pext_u64(r.edge[j],ms[x])==(1u<<j));
 }
 cout<<"MARK CODE LOSS "<<64*hosts.size()<<" EDGE MAPS 168 PASS"<<endl;
 for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(i!=j){
    U a=0;for(int z=0;z<7;z++)if(z!=j&&z!=i)a|=E8(i,z,7);
    int ix=i-(i>j);
    unsigned st=0;for(int y=0;y<6;y++)if(y!=ix)st|=1<<pair(ix,y);
    assert(_pext_u64(a,keepL[j])==st);
 }
 cout<<"FREE STAR MAPS 42 PASS"<<endl;
 for(int k=0;k<NMARK;k++){
    I norm=0;
    for(I t:hats[k]){assert(t%3==0&&abs(t)<=FH/4);norm+=t*t;}
    assert(hnorm[k]==norm && J(adjusted[k]-alpha[k])*3==J(2)*norm);
 }
 // Recover the 56 triangle complements and put every one of the 168 mark slots in bijection.
 auto bit=[](int a,int b,int c){
    array<int,3> t{a,b,c};sort(t.begin(),t.end());
    int h=0;
    for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++,h++)
      if(t==array<int,3>{i,j,k})return U(1)<<h;
    abort();
 };
 set<std::pair<int,int>> seen;
 for(int e=0;e<56;e++){
    auto &t=triples[e];assert(t.e==(U(1)<<e));
    for(int j=0;j<3;j++){
      assert(t.r[j]>=0&&t.r[j]<28&&t.i[j]>=0&&t.i[j]<6);
      assert(R6[t.r[j]].edge[t.i[j]]==t.e);
      assert(seen.insert({t.r[j],t.i[j]}).second);
    }
 }
 assert(seen.size()==168);
 cout<<"CUBIC NORMS "<<NMARK<<" EXTENSIONS 56 MARK BIJECTION 168 PASS"<<endl;
 // Rebuild f(X) at five anchors by explicit ordered triples, independently of R6, triples and foreach3().
 for(U g: {0ULL,71699975018903420ULL,71699975019279196ULL,71699975019951996ULL,62956934682099631ULL,
        53971519470025692ULL,71950699616721623ULL,35670664106654655ULL,61516108564903935ULL}){
    J reconstructed=0;int n=0;
    for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++){
      vector<int> root;for(int e=0;e<8;e++)if(e!=i&&e!=j&&e!=k)root.push_back(e);
      int core=0,m=0;
      for(int a:root)for(int b:root)if(a<b)for(int c:root)if(b<c)
          core|=int(bool(g&bit(a,b,c)))<<m++;
      assert(m==10&&core<1023);
      J sumL=0;
      for(int h=0;h<KTRI;h++){
         J product=1,constant=J(FH)*FH*FH;
         for(int x:{i,j,k}){
            int l=0;int t=0;
            for(int a:root)for(int b:root)if(a<b)l|=int(bool(g&bit(a,b,x)))<<t++;
            I fz=hats[ids5[core][l]][h];
            product*=FH+fz;constant+=J(FH)*FH*fz;
         }
         sumL+=product-constant;
      }
      reconstructed+=J(q-Q*int(bool(g&bit(i,j,k))))*sumL;n++;
    }
    assert(n==56&&reconstructed*5==corr3(g));
    cout<<"CUBIC RAW "<<g<<" SCORE "<<str(reconstructed*5)<<" PASS"<<endl;
 }
}
