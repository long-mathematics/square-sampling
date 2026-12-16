// Based on research/2026-10/order-five-symmetries/magic5_partition_count.cpp.
// Count reordering classes and components connected through a shared diagonal.
// Combine disjoint inclusive ranges FIRST through LAST using the supplied driver.
// As in the original counter, the CLI arguments are LAST FIRST.
// Combinatorial count of 5x5 normal magic squares by
// orthogonal partitions into 65-sum five-sets and diagonal matchings.
// Does NOT use the known total or enumerate individual magic-square arrays.
#include <bits/stdc++.h>
using namespace std;
using U64=uint64_t;
constexpr int N=25, K=5, FULL=(1<<25)-1;
struct Block{int mask;array<int,5> vals;};
vector<Block> blocks;
vector<int> contain[25];
vector<array<U64,22>> compatible;
vector<array<uint8_t,5>> perms;
U64 adj[120][2]{};
int selectedRows[5],selectedCols[5];
int candid[1400],candN, colval[1400][5];
vector<int> bynum[25];
U64 rowParts=0,orthPairs=0, magicMatchPair=0;
U64 nPartsLimit=0, firstPart=1;
int complementIndex[1400];
int mult=1;
U64 fixedPart=0, processedPart=0;
bool stopNow=false;
// A diagonal matching has 15 compatible neighbors, so at most 900
// undirected edges are possible. Ignore isolated matchings in components.
U64 classes[901]{}, components[901]{}, by_components[121]{};
U64 isolated_only=0, no_match=0, split_mass=0;
void eval(){
  orthPairs+=mult;
  uint8_t a[25];
  for(int j=0;j<5;j++)for(int i=0;i<5;i++)a[5*i+j]=colval[selectedCols[j]][i];
  U64 valid[2]={0,0};
  for(int k=0;k<120;k++){
    auto &p=perms[k];
    int sum=a[p[0]]+a[5+p[1]]+a[10+p[2]]+a[15+p[3]]+a[20+p[4]];
    if(sum==65) valid[k>>6] |= 1ULL<<(k&63);
  }
#ifdef CHECK_ALL
  // Second method. Every row partition is visited with unit weight.
  // Generate the undirected edges on valid vertices by counting the
  // common cells and the 2-cycles in the union of two matchings.
  int id[120],parent[120],weight[120]{},num=0;
  for(int w=0;w<2;w++) for(U64 z=valid[w];z;z&=z-1){
    parent[num]=num;
    id[num++]=64*w+__builtin_ctzll(z);
  }
  auto root=[&](int i){while(i!=parent[i])i=parent[i];return i;};
  int edges=0,groups=0;
  for(int i=0;i<num;i++) for(int j=0;j<i;j++){
    const auto &p=perms[id[i]], &q=perms[id[j]];
    int shared=0,swapped=0;
    for(int u=0;u<5;u++){
      shared+=p[u]==q[u];
      for(int v=0;v<u;v++) swapped+=(p[u]==q[v] && p[v]==q[u]);
    }
    if(shared!=1||swapped!=2)continue;
    int a=root(i), b=root(j);
    if(a!=b){ parent[b]=a; weight[a]+=weight[b]; }
    weight[a]++;
    edges++;
  }
  for(int i=0;i<num;i++) if(parent[i]==i&&weight[i]){
    groups++;
    components[weight[i]]++;
  }
#else
  U64 unseen[2]={valid[0],valid[1]};
  int edges=0, groups=0;
  while(unseen[0]||unseen[1]){
    int stack[120],size=0,degree_sum=0;
    auto push_bit = [&](int word, U64 bits){
      int bit=__builtin_ctzll(bits);
      unseen[word]&=~(1ULL<<bit);
      stack[size++]=64*word+bit;
    };
    int w=unseen[0]?0:1;
    push_bit(w,unseen[w]);
    while(size){
      int k=stack[--size];
      for(int word=0;word<2;word++){
        degree_sum+=__builtin_popcountll(valid[word]&adj[k][word]);
        U64 bits=unseen[word]&adj[k][word];
        while(bits){ push_bit(word,bits); bits&=bits-1; }
      }
    }
    assert(!(degree_sum%2) && degree_sum<=1800);
    if(degree_sum){
      groups++;
      components[degree_sum/2]+=mult;
      edges+=degree_sum/2;
    }
  }
#endif
  if(groups==6||edges==106){
    cerr<<"witness "<<edges<<" "<<groups;
    for(int x:a)cerr<<" "<<x;
    cerr<<"\n";
  }
  assert(edges<=900);
  classes[edges]+=mult;
  by_components[groups]+=mult;
  if(groups>1) split_mass+=mult*16*edges;
  if(!(valid[0]|valid[1])) no_match+=mult;
  else if(!edges) isolated_only+=mult;
  magicMatchPair+=(U64)mult*edges*2;
}
void colDfs(int depth,int covered){
  if(depth==5){eval();return;}
  int available=FULL^covered;
  int x=__builtin_ctz((unsigned)available);
  for(int id:bynum[x]){
    int m=blocks[candid[id]].mask;
    if((m&covered)==0){selectedCols[depth]=id;colDfs(depth+1, covered|m);}
  }
}
void countForRowPartition(){
  rowParts++;
  if(rowParts<firstPart)return;
  if(nPartsLimit && rowParts>nPartsLimit){stopNow=true;return;}
  array<int,5> other;
  for(int j=0;j<5;j++)other[j]=complementIndex[selectedRows[j]];
  sort(other.begin(),other.end(),[](int a,int b){return blocks[a].vals[0]<blocks[b].vals[0];});
  int cmp=0;
  for(int j=0;j<5;j++){int x=selectedRows[j],y=other[j];if(x!=y){cmp=(x<y?-1:1);break;}}
#ifndef CHECK_ALL
  if(cmp>0)return;
  mult=(cmp==0?1:2);
#endif
  if(cmp==0)fixedPart++;
  processedPart++;
  // AND bitsets for all five blocks to get columns intersecting each row exactly once.
  U64 common[22];
  for(int word=0;word<22;word++){
    U64 x=~0ULL;
    for(int i=0;i<5;i++)x &= compatible[selectedRows[i]][word];
    common[word]=x;
  }
  candN=0;
  for(auto &v:bynum)v.clear();
  for(int word=0;word<22;word++){
    U64 bits=common[word];
    while(bits){int bit=__builtin_ctzll(bits);bits&=bits-1;
      int id=word*64+bit;
      if(id>= (int)blocks.size())continue;
      candid[candN]=id;
      const auto &B=blocks[id];
      for(int k=0;k<5;k++){
        int v=__builtin_ctz((unsigned)(B.mask & blocks[selectedRows[k]].mask))+1;
        colval[candN][k]=v;
      }
      for(int v:B.vals)bynum[v-1].push_back(candN);
      candN++;
    }
  }
  colDfs(0,0);
}
void rowDfs(int depth,int covered){
  if(stopNow)return;
  if(depth==5){countForRowPartition();return;}
  int smallest=__builtin_ctz((unsigned)(FULL^covered));
  for(int id:contain[smallest]){
    int m=blocks[id].mask;
    if((m&covered)==0){selectedRows[depth]=id;rowDfs(depth+1,covered|m); if(stopNow)return;}
  }
}
int main(int argc,char **argv){
  if(argc>1)nPartsLimit=stoull(argv[1]);
  if(argc>2)firstPart=stoull(argv[2]);

  for(int a=1;a<=21;a++)for(int b=a+1;b<=22;b++)for(int c=b+1;c<=23;c++)for(int d=c+1;d<=24;d++){
    int e=65-a-b-c-d;
    if(e<=d||e>25)continue;
    Block s; s.mask=0; s.vals={a,b,c,d,e};
    for(int v:s.vals)s.mask |=1<<(v-1);
    int idx=blocks.size();blocks.push_back(s);
    for(int v:s.vals)contain[v-1].push_back(idx);
  }
  if(blocks.size()!=1394){cerr<<"Expected 1394 blocks; got "<<blocks.size()<<"\n";return 1;}
  unordered_map<int,int> blockId;
  for(int i=0;i<(int)blocks.size();i++)blockId[blocks[i].mask]=i;
  for(int i=0;i<(int)blocks.size();i++){
    int m=0;
    for(int v:blocks[i].vals)m|=1<<(25-v);
    complementIndex[i]=blockId.at(m);
  }
  compatible.resize(blocks.size());
  for(int i=0;i<(int)blocks.size();i++)for(int j=0;j<(int)blocks.size();j++)
    if(__builtin_popcount((unsigned)(blocks[i].mask&blocks[j].mask))==1)
      compatible[i][j/64]|=1ULL<<(j%64);
  array<int,5> p={0,1,2,3,4};
  do{array<uint8_t,5> q;for(int k=0;k<5;k++)q[k]=p[k];perms.push_back(q);}while(next_permutation(p.begin(),p.end()));
  for(int i=0;i<120;i++)for(int j=0;j<120;j++){
    int pi[5];for(int k=0;k<5;k++)pi[perms[i][k]]=k;
    int rel[5];for(int k=0;k<5;k++)rel[k]=pi[perms[j][k]];
    int fixed=0;bool invol=true;
    for(int k=0;k<5;k++){if(rel[k]==k)fixed++;if(rel[rel[k]]!=k)invol=false;}
    if(fixed==1&&invol)adj[i][j/64]|=1ULL<<(j%64);
  }
  rowDfs(0,0);
  cout<<"processed "<<processedPart<<"\nfixed "<<fixedPart<<"\n";
  cout<<"orthogonal "<<orthPairs<<"\nordered "<<magicMatchPair<<"\n";
  cout<<"no_match "<<no_match<<"\nisolated_only "<<isolated_only<<"\nsplit_mass "<<split_mass<<"\n";
  for(int i=0;i<=900;i++){
    if(classes[i]) cout<<"class_"<<i<<" "<<classes[i]<<"\n";
    if(components[i]) cout<<"component_"<<i<<" "<<components[i]<<"\n";
  }
  for(int i=0;i<=120;i++)if(by_components[i])
    cout<<"groups_"<<i<<" "<<by_components[i]<<"\n";
}
