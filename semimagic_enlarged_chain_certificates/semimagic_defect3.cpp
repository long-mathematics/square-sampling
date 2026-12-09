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
std::pair<int,int>bad(const Square&a){int r=0,c=0;for(int i=0;i<3;++i){r+=a[3*i]+a[3*i+1]+a[3*i+2]!=15;c+=a[i]+a[i+3]+a[i+6]!=15;}return{r,c};}
struct DSU{std::vector<int>p;explicit DSU(int n):p(n){std::iota(p.begin(),p.end(),0);}int root(int a){return p[a]==a?a:p[a]=root(p[a]);}void join(int a,int b){a=root(a);b=root(b);if(a!=b)p[b]=a;}};
int main(){Square a{1,2,3,4,5,6,7,8,9};std::vector<Square>states;std::vector<bool>proper;std::unordered_map<std::uint64_t,int>index;std::map<std::pair<int,int>,int>strata;do{auto[r,c]=bad(a);if(r<=2&&c<=2){int i=states.size();index[key(a)]=i;states.push_back(a);proper.push_back(r==0&&c==0);++strata[{r,c}];}}while(std::next_permutation(a.begin(),a.end()));DSU d(states.size());long edges=0;std::vector<int>degree(states.size());for(int i=0;i<(int)states.size();++i){a=states[i];for(int x=0;x<9;++x)for(int y=x+1;y<9;++y){std::swap(a[x],a[y]);auto it=index.find(key(a));if(it!=index.end()){d.join(i,it->second);++degree[i];if(i<it->second)++edges;}std::swap(a[x],a[y]);}}
std::map<int,int>sizes,props;std::map<int,int>dh;for(int i=0;i<(int)states.size();++i){++sizes[d.root(i)];props[d.root(i)]+=proper[i];++dh[degree[i]];}std::map<int,int>sh,ph;for(auto[r,s]:sizes){++sh[s];++ph[props[r]];}std::cout<<"{\"order\":3,\"definition\":\"At most two bad row sums and at most two bad column sums; arbitrary entry transpositions retained inside this space.\",\"states\":"<<states.size()<<",\"proper_states\":"<<std::count(proper.begin(),proper.end(),true)<<",\"undirected_edges\":"<<edges<<",\"components\":"<<sizes.size()<<",\"strata\":[";bool first=true;for(auto[rc,count]:strata){if(!first)std::cout<<',';first=false;std::cout<<"{\"bad_rows\":"<<rc.first<<",\"bad_columns\":"<<rc.second<<",\"count\":"<<count<<'}';}std::cout<<"],\"component_size_histogram\":{";first=true;for(auto[s,count]:sh){if(!first)std::cout<<',';first=false;std::cout<<'\"'<<s<<"\":"<<count;}std::cout<<"},\"proper_states_per_component_histogram\":{";first=true;for(auto[s,count]:ph){if(!first)std::cout<<',';first=false;std::cout<<'\"'<<s<<"\":"<<count;}std::cout<<"},\"degree_histogram\":{";first=true;for(auto[s,count]:dh){if(!first)std::cout<<',';first=false;std::cout<<'\"'<<s<<"\":"<<count;}std::cout<<"}}\n";}
