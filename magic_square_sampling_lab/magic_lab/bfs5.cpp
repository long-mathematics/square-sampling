#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

struct Move {
 uint8_t k,nconstraints,distance;
 std::array<uint8_t,8> positions,perm;
 std::array<uint8_t,12> plus,minus;
};

std::vector<Move> templates(){
 const int n=5,N=25;std::vector<Move>moves;long raw=0;
 for(int k=4;k<=8;++k){
  std::vector<std::vector<int>>perms;std::vector<int>p(k);std::iota(p.begin(),p.end(),0);
  do{bool der=true;for(int i=0;i<k;++i)if(p[i]==i)der=false;if(!der)continue;unsigned vis=0;int cycles=0;for(int i=0;i<k;++i)if(!(vis&(1u<<i))){++cycles;int t=i;do{vis|=1u<<t;t=p[t];}while(t!=i);}if(k-cycles<=4)perms.push_back(p);}while(std::next_permutation(p.begin(),p.end()));
  std::vector<int>s(k);std::iota(s.begin(),s.end(),0);
  while(true){std::array<int,5>rc{},cc{};for(int pos:s){++rc[pos/n];++cc[pos%n];}bool ok=true;for(int i=0;i<n;++i)if(rc[i]==1||cc[i]==1)ok=false;
   if(ok)for(const auto&p:perms){++raw;std::vector<std::pair<uint8_t,uint8_t>>constraints;bool possible=true;
    for(int line=0;line<12;++line){unsigned oldmask=0,newmask=0;for(int i=0;i<k;++i){int pos=s[i];bool in=line<5?pos/5==line:line<10?pos%5==line-5:line==10?pos/5==pos%5:pos/5+pos%5==4;if(in){oldmask|=1u<<i;newmask|=1u<<p[i];}}
      unsigned plus=newmask&~oldmask,minus=oldmask&~newmask;if(__builtin_popcount(plus)==1){possible=false;break;}if(plus){if(plus>minus)std::swap(plus,minus);constraints.push_back({plus,minus});}}
    if(!possible)continue;std::sort(constraints.begin(),constraints.end(),[](auto x,auto y){int sx=__builtin_popcount(x.first),sy=__builtin_popcount(y.first);return sx!=sy?sx<sy:x<y;});constraints.erase(std::unique(constraints.begin(),constraints.end()),constraints.end());Move m{};m.k=k;m.nconstraints=constraints.size();unsigned seen=0;int cycles=0;for(int j=0;j<k;++j)if(!(seen&(1u<<j))){++cycles;int t=j;do{seen|=1u<<t;t=p[t];}while(t!=j);}m.distance=k-cycles;for(int i=0;i<k;++i){m.positions[i]=s[i];m.perm[i]=p[i];}for(int i=0;i<m.nconstraints;++i){m.plus[i]=constraints[i].first;m.minus[i]=constraints[i].second;}moves.push_back(m);
   }
   int t=k-1;while(t>=0&&s[t]==N-k+t)--t;if(t<0)break;++s[t];for(int i=t+1;i<k;++i)s[i]=s[i-1]+1;
  }
 }
 std::cout<<"raw_templates "<<raw<<" viable_templates "<<moves.size()<<std::endl;return moves;
}

std::vector<std::pair<std::string,int>> neighbors(const std::string&a,const std::vector<Move>&moves){std::vector<std::pair<std::string,int>>out;
 for(const auto&m:moves){bool valid=true;for(int j=0;j<m.nconstraints;++j){int sum=0;unsigned x=m.plus[j],y=m.minus[j];while(x){int i=__builtin_ctz(x);x&=x-1;sum+=a[m.positions[i]];}while(y){int i=__builtin_ctz(y);y&=y-1;sum-=a[m.positions[i]];}if(sum){valid=false;break;}}
  if(valid){auto b=a;for(int i=0;i<m.k;++i)b[m.positions[i]]=a[m.positions[m.perm[i]]];out.push_back({std::move(b),m.distance});}
 }return out;
}

struct RunResult {std::vector<std::string> states;std::vector<int> parent;int witness=-1;};
RunResult run(const std::string&seed,const std::string&label,const std::vector<Move>&moves,int cap,double seconds,const std::unordered_map<std::string,int>*target=nullptr){
 int seedparity=0;for(int i=0;i<25;++i)for(int j=i+1;j<25;++j)seedparity^=(seed[i]>seed[j]);
 auto start=std::chrono::steady_clock::now();std::vector<std::string>states{seed};std::unordered_map<std::string,int>index{{seed,0}};std::vector<int>depth{0},parity{seedparity},parent{-1};std::map<int,long>degreehist,edgehist;int processed=0;bool stop=false;int maxdepth=0,witness=-1;
 while(processed<(int)states.size()){
  auto ns=neighbors(states[processed],moves);++degreehist[ns.size()];for(const auto&[b,distance]:ns){++edgehist[distance];auto [it,newone]=index.emplace(b,states.size());if(newone){states.push_back(b);depth.push_back(depth[processed]+1);parent.push_back(processed);parity.push_back(parity[processed]^(distance&1));maxdepth=std::max(maxdepth,depth.back());}if(target&&target->count(b)&&witness<0)witness=it->second;}++processed;
  if(processed%1000==0)std::cout<<label<<" progress processed "<<processed<<" discovered "<<states.size()<<std::endl;
  double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  if(witness>=0||(int)states.size()>=cap||elapsed>=seconds){stop=true;break;}
 }
 double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
 std::cout<<label<<" result closed "<<(!stop)<<" processed "<<processed<<" discovered "<<states.size()<<" max_depth "<<maxdepth<<" elapsed_seconds "<<elapsed<<" degree_histogram";for(auto[k,v]:degreehist)std::cout<<" "<<k<<":"<<v;std::cout<<std::endl;
 long odd=std::count(parity.begin(),parity.end(),1);std::cout<<label<<" parity_even "<<states.size()-odd<<" parity_odd "<<odd<<" directed_processed_edge_distances";for(auto[k,v]:edgehist)std::cout<<" "<<k<<":"<<v;std::cout<<std::endl;
 std::ofstream f("n5_bfs_"+label+(cap>2000?"_prefix":"")+".txt");for(int t=0;t<std::min(2001,(int)states.size());++t){const auto&a=states[t];for(int i=0;i<25;++i)f<<int(a[i])<<(i==24?'\n':' ');}
 return {std::move(states),std::move(parent),witness};
}

int main(int argc,char**argv){int cap=argc>1?std::stoi(argv[1]):2000;double seconds=argc>2?std::stod(argv[2]):25;bool certificate=argc>3;auto moves=templates();std::string siam(25,0),affine(25,0);int r=0,c=2;for(int v=1;v<=25;++v){siam[r*5+c]=v;int rr=(r+4)%5,cc=(c+1)%5;if(siam[rr*5+cc])r=(r+1)%5;else{r=rr;c=cc;}}for(int i=0;i<5;++i)for(int j=0;j<5;++j)affine[i*5+j]=5*((i+2*j)%5)+((i+3*j)%5)+1;auto s=run(siam,"siamese",moves,cap,seconds);std::unordered_map<std::string,int>target;for(int i=0;i<(int)s.states.size();++i)target.emplace(s.states[i],i);auto a=run(affine,"affine",moves,cap,seconds,certificate?&target:nullptr);int overlap=0;for(const auto&x:a.states)overlap+=target.count(x);std::cout<<"discovered_set_intersection "<<overlap<<std::endl;
if(certificate&&a.witness>=0){int si=target.at(a.states[a.witness]);std::vector<std::string>path;while(si>=0){path.push_back(s.states[si]);si=s.parent[si];}std::reverse(path.begin(),path.end());int ai=a.parent[a.witness];while(ai>=0){path.push_back(a.states[ai]);ai=a.parent[ai];}std::ofstream out("n5_connection_path.txt");for(const auto&x:path){for(int i=0;i<25;++i)out<<int(x[i])<<(i==24?'\n':' ');}std::cout<<"connection_certificate_edges "<<path.size()-1<<" states "<<path.size()<<std::endl;}}
