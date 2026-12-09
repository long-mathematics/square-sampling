#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
struct DSU {std::vector<int>p,s;explicit DSU(int n):p(n),s(n,1){std::iota(p.begin(),p.end(),0);}int root(int a){return p[a]==a?a:p[a]=root(p[a]);}void join(int a,int b){a=root(a);b=root(b);if(a==b)return;if(s[a]<s[b])std::swap(a,b);p[b]=a;s[a]+=s[b];}};
void report(DSU&d,const char*label,int N){std::map<int,int>h;for(int i=0;i<N;++i)if(d.root(i)==i)++h[d.s[i]];std::cout<<label;for(auto[s,n]:h)std::cout<<" "<<s<<":"<<n;std::cout<<"\n";}
int main(int argc,char**argv){std::ifstream f(argc>1?argv[1]:"magic4.txt");std::vector<std::array<int,16>>q;std::array<int,16>a;while(f>>a[0]){for(int i=1;i<16;++i)f>>a[i];q.push_back(a);}int N=q.size();DSU r2(N),c2(N),either2(N),box3(N);long edges2=0,edges3=0;for(int i=0;i<N;++i)for(int j=i+1;j<N;++j){int rm=0,cm=0,h=0;for(int p=0;p<16;++p)if(q[i][p]!=q[j][p]){rm|=1<<(p/4);cm|=1<<(p%4);++h;}int nr=__builtin_popcount((unsigned)rm),nc=__builtin_popcount((unsigned)cm);if(nr<=2)r2.join(i,j);if(nc<=2)c2.join(i,j);if(nr<=2||nc<=2){either2.join(i,j);++edges2;}if(nr<=3&&nc<=3&&h<=8){box3.join(i,j);++edges3;}}
std::cout<<"two_row_or_col_edges "<<edges2<<" at_most_8_cells_in_3x3_edges "<<edges3<<"\n";report(r2,"two_rows",N);report(c2,"two_columns",N);report(either2,"two_rows_or_columns",N);report(box3,"eight_in_3x3",N);}
