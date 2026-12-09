// Independent combinatorial count of 5x5 normal magic squares by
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
int neighbors[120][15]; int neighN[120]{};
int relperm[120][120][5];
U64 distribution[16]{};
U64 sumAdditional[4]{};
U64 squaresAnyExtra=0;
U64 rowOppT[3]{};
U64 rowSwapTop=0; U64 typeMasks[8]{};


int candid[1400],candN, colval[1400][5];
vector<int> bynum[25];
U64 rowParts=0,orthPairs=0, magicMatchPair=0, magicSquares=0;
U64 nPartsLimit=0, firstPart=1;
int complementIndex[1400];
int mult=1;
U64 fixedPart=0, processedPart=0;
bool stopNow=false;
void eval(){
  orthPairs+=mult;
  uint8_t a[25];
  for(int j=0;j<5;j++)for(int i=0;i<5;i++)a[5*i+j]=colval[selectedCols[j]][i];
  U64 valid[2]={0,0};
  for(int k=0;k<120;k++){
    auto &p=perms[k];
    int sum=a[p[0]]+a[5+p[1]]+a[10+p[2]]+a[15+p[3]]+a[20+p[4]];
    if(sum==65)valid[k>>6]|=1ULL<<(k&63);
  }
  if(!(valid[0]|valid[1]))return;
  bool ok[120];
  for(int k=0;k<120;k++)ok[k]=(valid[k>>6]>>(k&63))&1;
  for(int i=0;i<120;i++){
    if(!ok[i])continue;
    int js[15],nj=0;
    for(int k=0;k<15;k++){
      int j=neighbors[i][k];
      if(ok[j])js[nj++]=j;
    }
    if(!nj)continue;
    distribution[nj]+=mult;
    magicMatchPair+=(U64)mult*nj;
    if(nj>1)squaresAnyExtra+=(U64)mult*nj;
    for(int b=0;b<nj;b++){
      const int* qb=relperm[i][js[b]];
      int rects=0;
      for(int h=0;h<5;h++)if(h<qb[h]){
        int z=qb[h];
        int ch=perms[i][h],cz=perms[i][z];
        int same=a[5*h+ch]+a[5*z+cz];
        int cross=a[5*h+cz]+a[5*z+ch];
        if(same==cross)rects++;
      }
      rowOppT[rects]+=mult;
      rowSwapTop+=4*mult*rects;
      int fb=-1;
      for(int h=0;h<5;h++)if(qb[h]==h){fb=h;break;}
      int tmask=0;
      for(int c=0;c<nj;c++){
        const int* qc=relperm[i][js[c]];
        int fc=-1;
        for(int h=0;h<5;h++)if(qc[h]==h){fc=h;break;}
        int cl=0;
        if(js[b]==js[c])cl=0;
        else if(fb==fc)cl=1;
        else if(qc[fb]==qb[fc])cl=2;
        else cl=3;
        sumAdditional[cl]+=mult;
        if(cl)tmask |= 1<<(cl-1);
      }
      typeMasks[tmask]+=mult;
    }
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
  array<int,5> other;
  for(int j=0;j<5;j++)other[j]=complementIndex[selectedRows[j]];
  sort(other.begin(),other.end(),[](int a,int b){return blocks[a].vals[0]<blocks[b].vals[0];});
  int cmp=0;
  for(int j=0;j<5;j++){int x=selectedRows[j],y=other[j];if(x!=y){cmp=(x<y?-1:1);break;}}
  if(cmp>0)return;
  mult=(cmp==0?1:2);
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
  auto begin=chrono::steady_clock::now();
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
    if(fixed==1&&invol){
      adj[i][j/64]|=1ULL<<(j%64);
      neighbors[i][neighN[i]++]=j;
    }
    for(int k=0;k<5;k++)relperm[i][j][k]=rel[k];
  }
  for(int i=0;i<120;i++)if(neighN[i]!=15){cerr<<"bad neighbors "<<i<<" "<<neighN[i]<<"\n";return 1;}
  rowDfs(0,0);
  double s=chrono::duration<double>(chrono::steady_clock::now()-begin).count();
  cout<<"rows visited: "<<rowParts-((nPartsLimit&&stopNow)?1:0)<<"; processed: "<<processedPart<<"; complement-fixed: "<<fixedPart<<"\n";
  cout<<"orthogonal pairs: "<<orthPairs<<"\n";
  cout<<"ordered valid diagonal-matching pairs: "<<magicMatchPair<<"\n";
  cout<<"magic squares = 8 * pairs = "<<8*magicMatchPair<<"\n";
  for(int k=0;k<16;k++)if(distribution[k])cout<<"degree "<<k<<" : "<<distribution[k]<<" weighted alpha occurrences\n";
  for(int cl=0;cl<4;cl++)cout<<"type "<<cl<<" ordered beta-gamma triples: "<<sumAdditional[cl]<<" ; square/q incidences "<<8*sumAdditional[cl]<<"\n";
  cout<<"squares with >1 symmetric diagonal: "<<8*squaresAnyExtra<<"\n";
  for(int k=0;k<3;k++)cout<<"opposite-row-pair count-"<<k<<": "<<rowOppT[k]<<"\n";
  cout<<"row 1/5 alone still magic (squares): "<<rowSwapTop<<"\n";
  for(int k=0;k<8;k++)cout<<"type presence mask "<<k<<" : "<<typeMasks[k]<<" labelled squares = "<<8*typeMasks[k]<<"\n";
  cout<<"seconds: "<<s<<"\n";
}
