#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <unordered_map>
#include <vector>
using Square=std::array<int,16>;
uint64_t key(const Square&a){uint64_t k=0;for(int j=0;j<16;++j)k|=uint64_t(a[j]-1)<<(4*j);return k;}
struct DSU {std::vector<int>p,s;explicit DSU(int n):p(n),s(n,1){std::iota(p.begin(),p.end(),0);}int root(int a){return p[a]==a?a:p[a]=root(p[a]);}void join(int a,int b){a=root(a);b=root(b);if(a==b)return;if(s[a]<s[b])std::swap(a,b);p[b]=a;s[a]+=s[b];}};
void report(DSU&d,const char*label,const std::vector<Square>&sq){std::map<int,int>h;for(int i=0;i<(int)sq.size();++i)if(d.root(i)==i)++h[d.s[i]];std::cout<<label;for(auto[s,n]:h)std::cout<<" "<<s<<":"<<n;std::cout<<"\n";for(int i=0;i<(int)sq.size();++i)if(d.s[d.root(i)]<sq.size()){std::cout<<"example_component_size "<<d.s[d.root(i)]<<" square";for(auto v:sq[i])std::cout<<" "<<v;std::cout<<"\n";break;}}
bool valid(const Square&a){for(int r=0;r<4;++r){int s=0;for(int c=0;c<4;++c)s+=a[r*4+c];if(s!=34)return false;}for(int c=0;c<4;++c){int s=0;for(int r=0;r<4;++r)s+=a[r*4+c];if(s!=34)return false;}return a[0]+a[5]+a[10]+a[15]==34 && a[3]+a[6]+a[9]+a[12]==34;}
int main(int argc,char**argv){
 int block=argc>2?std::stoi(argv[2]):2;
 std::ifstream f(argc>1?argv[1]:"magic4.txt");std::vector<Square>sq;Square a;
 while(f>>a[0]){for(int j=1;j<16;++j)f>>a[j];sq.push_back(a);}
 std::unordered_map<uint64_t,int>idx;for(int i=0;i<(int)sq.size();++i)idx[key(sq[i])]=i;
 DSU rowonly(sq.size()),both(sq.size());
 std::vector<std::vector<int>>groups;for(int mask=0;mask<16;++mask)if(__builtin_popcount((unsigned)mask)==block){std::vector<int>r;for(int j=0;j<4;++j)if(mask&(1<<j))r.push_back(j);groups.push_back(r);}
 std::vector<std::vector<int>>perms;std::vector<int>p(block);std::iota(p.begin(),p.end(),0);do{perms.push_back(p);}while(std::next_permutation(p.begin(),p.end()));
 long directed=0;
 for(int id=0;id<(int)sq.size();++id){const auto&x=sq[id];
  for(int transpose=0;transpose<2;++transpose)for(auto&rows:groups)
  for(auto&p0:perms)for(auto&p1:perms)for(auto&p2:perms)for(auto&p3:perms){
   std::array<const std::vector<int>*,4>ps{&p0,&p1,&p2,&p3};Square y=x;
   for(int c=0;c<4;++c)for(int r=0;r<block;++r){int r0=rows[r],r1=rows[(*ps[c])[r]];y[transpose?c*4+r0:r0*4+c]=x[transpose?c*4+r1:r1*4+c];}
   if(!valid(y)||y==x)continue;auto j=idx.at(key(y));if(transpose==0)rowonly.join(id,j);both.join(id,j);++directed;
  }
 }
 std::cout<<"block_size "<<block<<" directed_move_descriptions "<<directed<<"\n";
 report(rowonly,"rows_only_component_sizes",sq);report(both,"rows_and_columns_component_sizes",sq);
 for(int id=0;id<(int)sq.size();++id){const auto&x=sq[id];for(int refl=0;refl<2;++refl)for(int rot=0;rot<4;++rot){Square y;for(int r=0;r<4;++r)for(int c=0;c<4;++c){int u=r,v=refl?3-c:c;for(int t=0;t<rot;++t){int z=u;u=v;v=3-z;}y[u*4+v]=x[r*4+c];}both.join(id,idx.at(key(y)));}Square y;for(int j=0;j<16;++j)y[j]=17-x[j];both.join(id,idx.at(key(y)));}
 report(both,"plus_D4_and_complement_component_sizes",sq);
}
