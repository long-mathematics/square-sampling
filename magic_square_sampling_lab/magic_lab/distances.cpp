#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
struct DSU {
 std::vector<int> p,s;
 explicit DSU(int n):p(n),s(n,1){std::iota(p.begin(),p.end(),0);}
 int root(int a){return p[a]==a?a:p[a]=root(p[a]);}
 void join(int a,int b){a=root(a);b=root(b);if(a==b)return;if(s[a]<s[b])std::swap(a,b);p[b]=a;s[a]+=s[b];}
};
int main(int argc,char**argv){
 std::ifstream f(argc>1?argv[1]:"magic4.txt");
 std::vector<std::array<int,16>> q;
 std::array<int,16>a;
 while(f>>a[0]){for(int i=1;i<16;++i)f>>a[i];q.push_back(a);}
 std::array<long,17>hist{};
 std::vector<DSU>d;
 for(int k=0;k<=16;++k)d.emplace_back(q.size());
 int minimum=17;std::pair<int,int>ex;
 for(int i=0;i<(int)q.size();++i)for(int j=i+1;j<(int)q.size();++j){
  int h=0;for(int k=0;k<16;++k)h+=(q[i][k]!=q[j][k]);
  ++hist[h]; if(h<minimum){minimum=h;ex={i,j};}
  for(int k=h;k<=16;++k)d[k].join(i,j);
 }
 std::cout<<"minimum_hamming_distance "<<minimum<<"\n";
 for(int k=0;k<=16;++k)if(hist[k])std::cout<<"distance "<<k<<" pairs "<<hist[k]<<"\n";
 for(int k=0;k<=16;++k){std::map<int,int>sizes;for(int i=0;i<(int)q.size();++i)if(d[k].root(i)==i)++sizes[d[k].s[i]];std::cout<<"threshold "<<k<<" component_sizes";for(auto [s,n]:sizes)std::cout<<" "<<s<<":"<<n;std::cout<<"\n";}
 for(int i:{ex.first,ex.second}){std::cout<<"example";for(auto x:q[i])std::cout<<" "<<x;std::cout<<"\n";}
}
