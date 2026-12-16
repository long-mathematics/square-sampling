// Order-five census of classes connected by changing at most k line sets
// on one side, allowing any valid diagonal reordering at each endpoint.
// The exact cover and matching test follow ../transformations/classes.cpp.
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
U64 rowParts=0;
U64 nPartsLimit=0, firstPart=1;

bool stopNow=false;
ofstream out;
U64 pack(int *part){
  U64 code=0;
  for(int i=0;i<5;i++)code=(code<<11)|part[i];
  return code;
}
void eval(){
  // Tabulate an unordered pair of partitions once. Transposition gives
  // the reverse directed edge, column sets are ordered by least element.
  int cols[5];
  for(int j=0;j<5;j++)cols[j]=candid[selectedCols[j]];
  if(pack(selectedRows)>pack(cols))return;
  uint8_t a[25];
  for(int j=0;j<5;j++)for(int i=0;i<5;i++)a[5*i+j]=colval[selectedCols[j]][i];
  U64 valid[2]={0,0};
  for(int k=0;k<120;k++){
    auto &p=perms[k];
    int sum=a[p[0]]+a[5+p[1]]+a[10+p[2]]+a[15+p[3]]+a[20+p[4]];
    if(sum==65) valid[k>>6] |= 1ULL<<(k&63);
  }
  int pairs=0;
  for(int w=0;w<2;w++)for(U64 z=valid[w];z;z&=z-1){
    int k=64*w+__builtin_ctzll(z);
    pairs+=popcount(valid[0]&adj[k][0])+popcount(valid[1]&adj[k][1]);
  }
  if(pairs){
    assert(pairs%2==0&&pairs/2<=255);
    U64 data[2]={pack(selectedRows),pack(cols)|(U64(pairs/2)<<56)};
    out.write(reinterpret_cast<char*>(data),sizeof(data));
  }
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
  if(argc!=4)throw runtime_error("pass FIRST LAST OUT");
  firstPart=stoull(argv[1]);nPartsLimit=stoull(argv[2]);
  out.exceptions(ios::badbit|ios::failbit);
  out.open(argv[3],ios::binary);
  for(int a=1;a<=21;a++)for(int b=a+1;b<=22;b++)for(int c=b+1;c<=23;c++)for(int d=c+1;d<=24;d++){
    int e=65-a-b-c-d;
    if(e<=d||e>25)continue;
    Block s; s.mask=0; s.vals={a,b,c,d,e};
    for(int v:s.vals)s.mask |=1<<(v-1);
    int idx=blocks.size();blocks.push_back(s);
    for(int v:s.vals)contain[v-1].push_back(idx);
  }
  if(blocks.size()!=1394){cerr<<"Expected 1394 blocks; got "<<blocks.size()<<"\n";return 1;}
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
  out.close();
}
