#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <unordered_map>
#include <vector>
using Square=std::array<int,9>;
std::uint64_t key(const Square&a){std::uint64_t k=0;for(int i=0;i<9;++i)k|=std::uint64_t(a[i]-1)<<(4*i);return k;}
std::pair<bool,bool>eligible(const Square&a){std::array<int,3>r{},c{};for(int i=0;i<3;++i){r[i]=a[3*i]+a[3*i+1]+a[3*i+2]-15;c[i]=a[i]+a[i+3]+a[i+6]-15;}std::sort(r.begin(),r.end());std::sort(c.begin(),c.end());std::array<int,3>zero{0,0,0},unit{-1,0,1};return{(r==zero||r==unit)&&(c==zero||c==unit),r==zero&&c==zero};}
struct DSU{std::vector<int>p;explicit DSU(int n):p(n){std::iota(p.begin(),p.end(),0);}int root(int a){return p[a]==a?a:p[a]=root(p[a]);}void join(int a,int b){a=root(a);b=root(b);if(a!=b)p[b]=a;}};
void report(DSU&d,const std::vector<bool>&proper,long edges){std::map<int,int>size,props;for(int i=0;i<(int)proper.size();++i){++size[d.root(i)];props[d.root(i)]+=proper[i];}std::map<int,int>h,ph;for(auto[r,s]:size){++h[s];++ph[props[r]];}std::cout<<"{\"edges\":"<<edges<<",\"components\":"<<size.size()<<",\"component_size_histogram\":{";bool first=true;for(auto[s,k]:h){if(!first)std::cout<<',';first=false;std::cout<<'\"'<<s<<"\":"<<k;}std::cout<<"},\"proper_states_per_component_histogram\":{";first=true;for(auto[s,k]:ph){if(!first)std::cout<<',';first=false;std::cout<<'\"'<<s<<"\":"<<k;}std::cout<<"}}";}
int main(){Square a{1,2,3,4,5,6,7,8,9};std::vector<Square>states;std::vector<bool>proper;std::unordered_map<std::uint64_t,int>index;do{auto[ok,pr]=eligible(a);if(ok){index[key(a)]=states.size();states.push_back(a);proper.push_back(pr);}}while(std::next_permutation(a.begin(),a.end()));DSU adjacent(states.size()),all(states.size());long ae=0,be=0;for(int i=0;i<(int)states.size();++i){a=states[i];for(int x=0;x<9;++x)for(int y=x+1;y<9;++y){bool consecutive=(a[x]+1==a[y]||a[y]+1==a[x]);std::swap(a[x],a[y]);auto it=index.find(key(a));if(it!=index.end()){all.join(i,it->second);if(i<it->second)++be;if(consecutive){adjacent.join(i,it->second);if(i<it->second)++ae;}}std::swap(a[x],a[y]);}}std::cout<<"{\"order\":3,\"states\":"<<states.size()<<",\"proper_states\":"<<std::count(proper.begin(),proper.end(),true)<<",\"unit_defect_definition\":\"Each row/column defect vector is zero or a permutation of (-1,0,1).\",\"adjacent_value_swaps\":";report(adjacent,proper,ae);std::cout<<",\"arbitrary_entry_swaps\":";report(all,proper,be);std::cout<<"}\n";}
