// Independent exhaustive distance-four neighbourhood checker.
// Intentionally does not include magic_trade_graph.hpp, its pruned catalogue,
// or any cached graph.  It enumerates every changed support occupying <=4
// rows/columns and every fixed-point-free relative permutation of distance<=4.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Square=std::vector<int>;
struct Perm{std::vector<int>p;int distance;};
struct Template{std::vector<int>cells,permutation;int distance;};

bool next(std::vector<int>&a,int total){int k=a.size(),j=k-1;while(j>=0&&a[j]==total-k+j)--j;if(j<0)return false;++a[j];for(int i=j+1;i<k;++i)a[i]=a[i-1]+1;return true;}
std::vector<std::vector<int>> combinations(int n,int k){std::vector<std::vector<int>>v;if(k>n)return v;std::vector<int>a(k);std::iota(a.begin(),a.end(),0);do{v.push_back(a);}while(next(a,n));return v;}
bool magic(const Square&a,int n){if((int)a.size()!=n*n)return false;std::vector<bool>seen(n*n+1);std::vector<long long>rs(n),cs(n);long long main=0,anti=0,target=1LL*n*(n*n+1)/2;for(int r=0;r<n;++r)for(int c=0;c<n;++c){int v=a[r*n+c];if(v<1||v>n*n||seen[v])return false;seen[v]=true;rs[r]+=v;cs[c]+=v;if(r==c)main+=v;if(r+c==n-1)anti+=v;}return main==target&&anti==target&&std::all_of(rs.begin(),rs.end(),[=](auto s){return s==target;})&&std::all_of(cs.begin(),cs.end(),[=](auto s){return s==target;});}
int distance(const Square&a,const Square&b){int N=a.size();std::vector<int>p(N);std::vector<bool>s(N);for(int i=0;i<N;++i)p[a[i]-1]=b[i]-1;int cycles=0;for(int i=0;i<N;++i)if(!s[i]){++cycles;int t=i;do{s[t]=true;t=p[t];}while(t!=i);}return N-cycles;}

int main(int argc,char**argv){try{
 if(argc!=3)throw std::runtime_error("Usage: stress_exhaustive n square.txt");int n=std::stoi(argv[1]);if(n<2||n>100)throw std::runtime_error("Use 2<=n<=100.");Square a(n*n);std::ifstream input(argv[2]);for(int&v:a)if(!(input>>v))throw std::runtime_error("Incomplete input.");if(!magic(a,n))throw std::runtime_error("Input is not normal magic.");auto start=std::chrono::steady_clock::now();
 std::array<std::vector<Perm>,9>perms;
 for(int k=4;k<=8;++k){std::vector<int>p(k);std::iota(p.begin(),p.end(),0);do{bool fixed=false;for(int i=0;i<k;++i)fixed|=p[i]==i;if(fixed)continue;std::vector<bool>seen(k);int cycles=0;for(int i=0;i<k;++i)if(!seen[i]){++cycles;int t=i;do{seen[t]=true;t=p[t];}while(t!=i);}if(k-cycles<=4)perms[k].push_back({p,k-cycles});}while(std::next_permutation(p.begin(),p.end()));}
 std::array<std::vector<std::vector<int>>,5>sets;for(int k=2;k<=4;++k)sets[k]=combinations(n,k);
 std::uint64_t candidates=0,semimagic=0,total=0;std::map<int,std::uint64_t>bydist;std::vector<Square>neighbors;
 std::cout<<"{\"order\":"<<n<<",\"input_verified_normal_magic\":true,\"input\":[";for(int i=0;i<n*n;++i){if(i)std::cout<<',';std::cout<<a[i];}std::cout<<"],\"cases\":[";bool first=true;
 for(int nr=2;nr<=std::min(4,n);++nr)for(int nc=2;nc<=std::min(4,n);++nc)
 for(int k=std::max({4,2*nr,2*nc});k<=std::min(8,nr*nc);++k){
  std::vector<Template>templates;std::uint64_t supports=0;for(const auto&s:combinations(nr*nc,k)){std::vector<int>rc(nr),cc(nc);for(int x:s){++rc[x/nc];++cc[x%nc];}if(std::any_of(rc.begin(),rc.end(),[](int x){return x<2;})||std::any_of(cc.begin(),cc.end(),[](int x){return x<2;}))continue;++supports;for(const auto&p:perms[k])templates.push_back({s,p.p,p.distance});}
  std::uint64_t case_candidates=0,case_semimagic=0,case_magic=0;
  for(const auto&rs:sets[nr])for(const auto&cs:sets[nc]){int values[16],positions[16];for(int r=0;r<nr;++r)for(int c=0;c<nc;++c){positions[r*nc+c]=rs[r]*n+cs[c];values[r*nc+c]=a[positions[r*nc+c]];}
   for(const auto&t:templates){++case_candidates;int row_delta[4]={},col_delta[4]={};bool good=true;for(int i=0;i<k;++i){int pos=t.cells[i],r=pos/nc,c=pos%nc;int delta=values[t.cells[t.permutation[i]]]-values[pos];row_delta[r]+=delta;col_delta[c]+=delta;if((i+1==k||t.cells[i+1]/nc!=r)&&row_delta[r]){good=false;break;}}if(!good)continue;for(int c=0;c<nc;++c)if(col_delta[c])good=false;if(!good)continue;++case_semimagic;
    int main_delta=0,anti_delta=0;for(int i=0;i<k;++i){int loc=t.cells[i],pos=positions[loc],delta=values[t.cells[t.permutation[i]]]-values[loc];if(pos/n==pos%n)main_delta+=delta;if(pos/n+pos%n==n-1)anti_delta+=delta;}if(main_delta||anti_delta)continue;
    Square b=a;for(int i=0;i<k;++i)b[positions[t.cells[i]]]=values[t.cells[t.permutation[i]]];if(!magic(b,n)||distance(a,b)!=t.distance)throw std::runtime_error("Internal neighbour verification failed.");neighbors.push_back(std::move(b));++case_magic;++bydist[t.distance];
   }
  }
  candidates+=case_candidates;semimagic+=case_semimagic;total+=case_magic;
  if(!first)std::cout<<',';first=false;std::cout<<"{\"rows\":"<<nr<<",\"columns\":"<<nc<<",\"changed_cells\":"<<k<<",\"support_patterns\":"<<supports<<",\"permutations_per_support\":"<<perms[k].size()<<",\"candidates\":"<<case_candidates<<",\"semimagic_neighbors\":"<<case_semimagic<<",\"magic_neighbors\":"<<case_magic<<'}';
 }
 std::sort(neighbors.begin(),neighbors.end());if(std::adjacent_find(neighbors.begin(),neighbors.end())!=neighbors.end())throw std::runtime_error("Duplicate neighbour.");double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();std::cout<<"],\"candidate_count\":"<<candidates<<",\"semimagic_neighbor_count\":"<<semimagic<<",\"magic_neighbor_count\":"<<total<<",\"seconds\":"<<seconds<<",\"by_cayley_distance\":{";first=true;for(auto[d,count]:bydist){if(!first)std::cout<<',';first=false;std::cout<<'\"'<<d<<"\":"<<count;}std::cout<<"},\"isolated\":"<<(total==0?"true":"false")<<"}\n";
 return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
