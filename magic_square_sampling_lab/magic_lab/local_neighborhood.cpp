#include <algorithm>
#include <array>
#include <chrono>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>

// Enumerate all magic neighbours within four entry transpositions.
// Any changed-cell support has size <=8, and cannot have a singleton in
// any affected row or column.  For each support enumerate precisely the
// fixed-point-free relative permutations of Cayley distance <=4.
int main(int argc,char**argv){
 const int n=5,N=25;std::vector<int>a(N,0);
 int r=0,c=n/2;for(int v=1;v<=N;++v){a[r*n+c]=v;int rr=(r+n-1)%n,cc=(c+1)%n;if(a[rr*n+cc])r=(r+1)%n;else{r=rr;c=cc;}}
 if(argc>1){std::ifstream in(argv[1]);for(int&v:a)in>>v;}
 std::ofstream out(argc>2?argv[2]:"n5_neighbors.txt");
 std::map<int,long>bydist,bysupport,validsupports,testedperms;
 for(int k=4;k<=8;++k){
  std::vector<std::pair<std::vector<int>,int>>perms;std::vector<int>p(k);std::iota(p.begin(),p.end(),0);
  do{bool der=true;for(int i=0;i<k;++i)if(p[i]==i)der=false;if(!der)continue;unsigned vis=0;int cycles=0;for(int i=0;i<k;++i)if(!(vis&(1u<<i))){++cycles;int t=i;do{vis|=1u<<t;t=p[t];}while(t!=i);}int distance=k-cycles;if(distance<=4)perms.push_back({p,distance});}while(std::next_permutation(p.begin(),p.end()));
  std::vector<int>s(k);std::iota(s.begin(),s.end(),0);
  while(true){
   std::array<int,5>rc{},cc{};for(int pos:s){++rc[pos/n];++cc[pos%n];}
   bool ok=true;for(int i=0;i<n;++i)if(rc[i]==1||cc[i]==1)ok=false;
   if(ok){++validsupports[k];for(const auto&[p,d]:perms){++testedperms[k];std::array<int,5>dr{},dc{};int dd=0,da=0;for(int i=0;i<k;++i){int pos=s[i],delta=a[s[p[i]]]-a[pos];dr[pos/n]+=delta;dc[pos%n]+=delta;if(pos/n==pos%n)dd+=delta;if(pos/n+pos%n==n-1)da+=delta;}bool magic=(dd==0&&da==0);for(int i=0;i<n;++i)if(dr[i]||dc[i])magic=false;if(magic){++bydist[d];++bysupport[k];auto b=a;for(int i=0;i<k;++i)b[s[i]]=a[s[p[i]]];for(int i=0;i<N;++i)out<<b[i]<<(i==N-1?'\n':' ');}}}
   int t=k-1;while(t>=0&&s[t]==N-k+t)--t;if(t<0)break;++s[t];for(int i=t+1;i<k;++i)s[i]=s[i-1]+1;
  }
 }
 std::cout<<"initial_square";for(int v:a)std::cout<<" "<<v;std::cout<<"\n";
 for(auto[k,v]:validsupports)std::cout<<"support_size "<<k<<" possible_supports "<<v<<" tested_permutations "<<testedperms[k]<<" magic_neighbours "<<bysupport[k]<<"\n";
 for(auto[k,v]:bydist)std::cout<<"cayley_distance "<<k<<" magic_neighbours "<<v<<"\n";
}
