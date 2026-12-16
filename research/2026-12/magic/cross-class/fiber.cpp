// Exact counts with one partition and a subset of the opposite blocks fixed.
// Pass N, number of free columns and mode. Read row sets on stdin.
// First n-free columns are pinned. Only fresh modes require a semimagic seed.
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
static inline U bit(int i){return U(1)<<i;}
static inline int low(U x){assert(x);return countr_zero(x);}
using Mask=vector<U>;
int n,k,f,target,owner[64],seed[8][8],width,words;
U R[8],col[8],original[8],pinned,all;
bool share, fresh, listing;
vector<U> candidates,diag;
vector<Mask> disj,hit;
vector<array<unsigned char,8>> perms;
vector<int> bounds;
string mode;
U leaves=0,supported=0,edges=0,partial=0,code=0;
using big=__uint128_t;
string num(big x){if(!x)return "0";string s;while(x){s+=char(48+x%10);x/=10;}reverse(s.begin(),s.end());return s;}
// Choose one value in every row block. A diagonal must touch each pinned
// column exactly once. A free column may not touch a pinned column.
void gen(int i,U mask,int sum,int used,bool line){
 if(i==n){
   if(sum==target && (!line||popcount(unsigned(used))==f))
     (line?diag:candidates).push_back(mask);
   return;
 }
 if(line && f-popcount(unsigned(used))>n-i)return;
 for(int j=0;j<n;j++){
   if(j<f&&(!line||(used&(1<<j))))continue;
   int x=seed[i][j];
   gen(i+1,mask|bit(x),sum+x+1,used|(j<f?1<<j:0),line);
 }
}
// Matching represented as the row belonging to each column.
using P=array<unsigned char,8>;
bool compatible(const P& a,const P& b){
 int q[8],fixed=0;
 for(int j=0;j<n;j++){q[a[j]]=b[j];fixed+=a[j]==b[j];}
 if(fixed!=n%2)return false;
 for(int i=0;i<n;i++)if(q[q[i]]!=i)return false;
 return true;
}
U naive(){
 int v[8][8];
 for(int j=0;j<n;j++)for(int i=0;i<n;i++)v[j][i]=low(col[j]&R[i])+1;
 vector<P> live;
 U ans=0;
 for(auto &p:perms){
   int sum=0;for(int j=0;j<n;j++)sum+=v[j][p[j]];
   if(sum!=target)continue;
   for(auto &q:live)ans+=compatible(p,q);
   live.push_back(p);
 }
 return ans;
}
// A permutation of n rows is determined by its first n-1 images.
// Cache every compatible neighbor with smaller rank for dense leaves.
vector<uint16_t> lookup,lower_ids;
vector<int> offsets;
vector<U> stamp;
int packed(const P& a){
 int code=0;
 for(int j=0;j<n-1;j++)code=8*code+a[j];
 return code;
}
void precompute(){
 vector<int> v(n);iota(v.begin(),v.end(),0);
 vector<P> involutions;
 do{
   P p{};for(int j=0;j<n;j++)p.at(j)=v[j];
   perms.push_back(p);
   bool ok=true;int fixed=0;
   for(int i=0;i<n;i++){ok&=p[p[i]]==i;fixed+=p[i]==i;}
   if(ok&&fixed==n%2)involutions.push_back(p);
 }while(next_permutation(v.begin(),v.end()));
 if(mode=="plain")return;
 lookup.resize(1<<(3*(n-1)));stamp.resize(perms.size());
 for(int i=0;i<(int)perms.size();i++)lookup[packed(perms[i])]=i;
 for(int i=0;i<(int)perms.size();i++){
   offsets.push_back(lower_ids.size());
   for(auto &t:involutions){
     P q{};
     for(int j=0;j<n;j++)q[j]=t[perms[i][j]];
     int k=lookup[packed(q)];
     if(k<i)lower_ids.push_back(k);
   }
 }
 offsets.push_back(lower_ids.size());
}
// Expand one unordered pair of diagonals. For each choice of main diagonal
// order and orient its reversal pairs on the column side.
void expand(int first,int second){
 for(int flip=0;flip<2;flip++,swap(first,second)){
   auto &p=perms[first];auto &q=perms[second];
   int inv[8],rev[8],c[8]{};
   for(int j=0;j<n;j++)inv[p[j]]=j;
   vector<int> pairs;
   for(int j=0;j<n;j++){
     rev[j]=inv[q[j]];
     if(j<rev[j])pairs.push_back(j);
     if(j==rev[j])c[n/2]=j;
   }
   assert(int(pairs.size())==n/2);
   do{
     for(int bits=0;bits<(1<<(n/2));bits++){
       for(int i=0;i<n/2;i++){
         int j=pairs[i];
         c[i]=(bits>>i)&1?rev[j]:j;
         c[n-1-i]=rev[c[i]];
       }
       for(int i=0;i<n;i++)for(int j=0;j<n;j++)
         cout<<low(R[p[c[i]]]&col[c[j]])+1<<(i==n-1&&j==n-1?'\n':' ');
     }
   }while(next_permutation(pairs.begin(),pairs.end()));
 }
}
U accelerated(const Mask &active){
 static vector<int> list;
 list.clear();
 if(!share){
   int v[8][8];
   for(int j=0;j<n;j++)for(int i=0;i<n;i++)v[j][i]=low(col[j]&R[i])+1;
   for(int idx=0;idx<(int)perms.size();idx++){
     auto &p=perms[idx];
     int sum=0;for(int j=0;j<n;j++)sum+=v[j][p[j]];
     if(sum==target){list.push_back(idx);stamp[idx]=leaves;}
   }
 }else for(int w=0;w<words;w++)for(U z=active[w];z;z&=z-1){
   U d=diag[64*w+low(z)];
   int pack=0;
   for(int j=0;j<n-1;j++)pack=8*pack+owner[low(d&col[j])];
   int idx=lookup[pack];list.push_back(idx);stamp[idx]=leaves;
 }
 U ans=0;
 if(list.size()<(n<7?4:12)){
   for(int i=0;i<(int)list.size();i++)for(int j=0;j<i;j++)
     if(compatible(perms[list[i]],perms[list[j]])){
       ans++;if(listing)expand(list[i],list[j]);
     }
 }else{
   for(int i:list)for(int j=offsets[i];j<offsets[i+1];j++)
     if(stamp[lower_ids[j]]==leaves){
       ans++;if(listing)expand(i,lower_ids[j]);
     }
 }
 return ans;
}
void record(const Mask& active){
 leaves++;
 U e=mode=="plain"?naive():accelerated(active);
 if(mode=="check" && e!=naive())throw runtime_error("diagonal count disagrees");
 if(!e)return;
 if(edges>UINT64_MAX-e)throw overflow_error("edge count");
 supported++;edges+=e;
 U h=0;
 for(int i=0;i<n;i++)h=(h^col[i])*0x9E3779B97F4A7C15ULL;
 code+=h*e;
 if(mode=="emit"||mode=="emit-fresh"){
   cout<<e;
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)cout<<" "<<low(col[j]&R[i])+1;
   cout<<"\n";
 }
}
// Columns in a cover are uniquely ordered by their intersections with R[0].
// One block is forced by the total. Every surviving transversal hits it once.
void visit(int depth,U available,const Mask& freeSet,const Mask& live){
 if(depth==k-1){
   if(fresh && available==original[n-1])return;
   col[n-1]=available;
   record(live);
   return;
 }
 int lo=bounds[depth],hi=bounds[depth+1];
 if(lo==hi)return;
 Mask next(width),active(words);
 for(int w=lo/64;w<=(hi-1)/64;w++){
   U z=freeSet[w];
   if(w==lo/64)z&=~U(0)<<(lo%64);
   if(w==(hi-1)/64 && hi%64)z&=bit(hi%64)-1;
   for(;z;z&=z-1){
     int id=64*w+low(z);
     U block=candidates[id];
     if(fresh && block==original[f+depth])continue;
     col[f+depth]=block;
     if(depth<k-2)for(int j=bounds[depth+1]/64;j<width;j++)
       next[j]=freeSet[j]&disj[id][j];
     if(share){
       bool any=false;
       for(int j=0;j<words;j++){active[j]=live[j]&hit[id][j];any|=active[j]!=0;}
       if(!any && mode!="check"){partial++;continue;}
     }
     visit(depth+1,available^block,next,active);
   }
 }
}
int main(int argc,char **argv){
 if(argc!=4)throw runtime_error("usage: fiber N FREE fast|plain|flat|check|emit|fresh|emit-fresh|list|list-fresh < seed");
 n=stoi(argv[1]);k=stoi(argv[2]);f=n-k;mode=argv[3];
 if(n<3||n>8||k<1||k>n||(n==8&&k>5)||(n==7&&k>6))throw runtime_error("unsupported size");
 fresh=(mode=="fresh"||mode=="emit-fresh"||mode=="list-fresh");
 listing=(mode=="list"||mode=="list-fresh");
 ios::sync_with_stdio(false);
 share=(mode!="plain"&&mode!="flat");
 if(share&&!fresh&&!listing&&mode!="fast"&&mode!="check"&&mode!="emit")throw runtime_error("bad mode");
 target=n*(n*n+1)/2;
 int sums[8]{};
 for(int i=0;i<n;i++){
   int s=0;
   for(int j=0;j<n;j++){
     int x;if(!(cin>>x)||x<1||x>n*n||(all&bit(x-1)))throw runtime_error("labels");
     sums[j]+=x;s+=x;--x;
     original[j]|=bit(x);seed[i][j]=x;R[i]|=bit(x);all|=bit(x);owner[x]=i;
     if(j<f){pinned|=bit(x);col[j]|=bit(x);}
   }
   if(s!=target)throw runtime_error("row sum");
 }
 for(int j=0;j<(fresh?n:f);j++)if(sums[j]!=target)throw runtime_error("column sum");
 auto t=chrono::steady_clock::now();
 gen(0,0,0,0,false);
 if(share)gen(0,0,0,0,true);
 precompute();
 int c=candidates.size();width=(c+63)/64;words=(diag.size()+63)/64;
 for(int j=f;j<n;j++){
   int start=j==f?0:bounds.back();bounds.push_back(start);
   if(j!=f)while(bounds.back()<c&&(candidates[bounds.back()]&bit(seed[0][j-1])))bounds.back()++;
 }
 bounds.push_back(c);
 disj.assign(c,Mask(width));hit.assign(c,Mask(words));
 for(int i=0;i<c;i++){
   for(int j=0;j<c;j++)if(!(candidates[i]&candidates[j]))disj[i][j/64]|=bit(j%64);
   for(int j=0;j<(int)diag.size();j++)if(has_single_bit(candidates[i]&diag[j]))hit[i][j/64]|=bit(j%64);
 }
 Mask live(words,~U(0));
 if(words && diag.size()%64)live.back()=bit(diag.size()%64)-1;
 visit(0,all^pinned,Mask(width,~U(0)),live);
 U factor=2;for(int j=1;j<=n/2;j++)factor*=2*j;
 if(listing||mode=="emit"||mode=="emit-fresh"){
   cout.flush();if(!cout)throw runtime_error("write failure");
 }
 cerr<<"order "<<n<<" free "<<k<<" mode "<<mode<<" candidates "<<c<<" transversals "<<diag.size()
     <<" leaves "<<leaves<<" pruned "<<partial<<" classes "<<supported<<" edges "<<edges<<" labeled "
     <<num(big(factor)*edges)<<" checksum "<<code<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<"\n";
}
