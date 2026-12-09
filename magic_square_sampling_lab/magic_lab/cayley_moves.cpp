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
void report(DSU&d,const std::string&label,int N){std::map<int,int>h;for(int i=0;i<N;++i)if(d.root(i)==i)++h[d.s[i]];std::cout<<label;for(auto[s,n]:h)std::cout<<" "<<s<<":"<<n;std::cout<<"\n";}
int main(int argc,char**argv){std::ifstream f(argc>1?argv[1]:"magic4.txt");std::ofstream edges(argc>2?argv[2]:"magic4_cayley4_edges.tsv");std::vector<Square>q;Square a;while(f>>a[0]){for(int i=1;i<16;++i)f>>a[i];q.push_back(a);}int N=q.size();std::vector<int>degree(N,0);std::vector<DSU>d;for(int r=0;r<=8;++r)d.emplace_back(N);DSU rectangle(N);std::array<long,16>hist{};std::unordered_map<uint64_t,int>ix;for(int i=0;i<N;++i)ix[key(q[i])]=i;
for(int i=0;i<N;++i)for(int j=i+1;j<N;++j){int p[16];unsigned visited=0;int cycles=0,rm=0,cm=0;for(int k=0;k<16;++k){p[q[i][k]-1]=q[j][k]-1;if(q[i][k]!=q[j][k]){rm|=1<<(k/4);cm|=1<<(k%4);}}for(int k=0;k<16;++k)if(!(visited&(1u<<k))){++cycles;int t=k;do{visited|=1u<<t;t=p[t];}while(t!=k);}int distance=16-cycles;++hist[distance];if(distance<=4){edges<<i<<"\t"<<j<<"\n";++degree[i];++degree[j];}for(int r=distance;r<=8;++r)d[r].join(i,j);if(__builtin_popcount((unsigned)rm)<=2||__builtin_popcount((unsigned)cm)<=2)rectangle.join(i,j);}
std::map<int,int>dh;for(int x:degree)++dh[x];std::cout<<"cayley4_degree_histogram";for(auto[k,v]:dh)std::cout<<" "<<k<<":"<<v;std::cout<<"\n";
for(int r=1;r<16;++r)if(hist[r])std::cout<<"cayley_distance "<<r<<" pairs "<<hist[r]<<"\n";for(int r=1;r<=8;++r)report(d[r],"cayley_threshold_"+std::to_string(r),N);report(rectangle,"two_row_or_column_rectangle",N);
for(int id=0;id<N;++id){const auto&x=q[id];for(int refl=0;refl<2;++refl)for(int rot=0;rot<4;++rot){Square y;for(int r=0;r<4;++r)for(int c=0;c<4;++c){int u=r,v=refl?3-c:c;for(int t=0;t<rot;++t){int z=u;u=v;v=3-z;}y[u*4+v]=x[r*4+c];}rectangle.join(id,ix.at(key(y)));}Square y;for(int j=0;j<16;++j)y[j]=17-x[j];rectangle.join(id,ix.at(key(y)));}report(rectangle,"rectangle_plus_D4_and_complement",N);}
