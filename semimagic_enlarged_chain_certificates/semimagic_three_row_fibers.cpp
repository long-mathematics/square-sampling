#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

// Exact conditional fiber counts for three chosen rows of the affine
// normal semimagic square. Every column independently permutes its three
// entries; the first two row sums are tracked, and the third is forced.
struct Result {std::uint64_t count;std::size_t largest_layer;};
Result fiber(int p,std::array<int,3>rows){
 const int target=p*(p*p+1)/2,width=target+1;
 std::vector<std::array<int,3>>columns(p);
 for(int j=0;j<p;++j)for(int i=0;i<3;++i)columns[j][i]=p*((rows[i]+2*j)%p)+((rows[i]+3*j)%p)+1;
 std::vector<int>minimum_remaining(p+1),maximum_remaining(p+1),prefix_total(p+1);
 for(int j=p-1;j>=0;--j){minimum_remaining[j]=minimum_remaining[j+1]+*std::min_element(columns[j].begin(),columns[j].end());maximum_remaining[j]=maximum_remaining[j+1]+*std::max_element(columns[j].begin(),columns[j].end());}
 for(int j=0;j<p;++j)prefix_total[j+1]=prefix_total[j]+std::accumulate(columns[j].begin(),columns[j].end(),0);
 std::vector<std::array<int,3>>perms;std::array<int,3>perm{0,1,2};do{perms.push_back(perm);}while(std::next_permutation(perm.begin(),perm.end()));
 std::vector<std::uint64_t>a(std::size_t(width)*width),b(a.size());a[0]=1;
 std::vector<int>active{0},next;std::size_t maximum=1;
 for(int j=0;j<p;++j){next.clear();int low=std::max(0,target-maximum_remaining[j+1]),high=std::min(target,target-minimum_remaining[j+1]);for(int key:active){auto count=a[key];a[key]=0;int s1=key/width,s2=key%width;for(auto perm:perms){int t1=s1+columns[j][perm[0]],t2=s2+columns[j][perm[1]],t3=prefix_total[j+1]-t1-t2;if(t1<low||t1>high||t2<low||t2>high||t3<low||t3>high)continue;int k=t1*width+t2;if(!b[k])next.push_back(k);b[k]+=count;}}a.swap(b);active.swap(next);maximum=std::max(maximum,active.size());}
 return {a[target*width+target],maximum};
}

std::uint64_t brute5(std::array<int,3>rows){const int p=5,target=65;std::vector<std::array<int,3>>perms;std::array<int,3>q{0,1,2};do{perms.push_back(q);}while(std::next_permutation(q.begin(),q.end()));std::uint64_t count=0;for(int code=0;code<7776;++code){int t=code,s1=0,s2=0;for(int j=0;j<5;++j){auto perm=perms[t%6];t/=6;int r1=rows[perm[0]],r2=rows[perm[1]];s1+=p*((r1+2*j)%p)+((r1+3*j)%p)+1;s2+=p*((r2+2*j)%p)+((r2+3*j)%p)+1;}count+=s1==target&&s2==target;}return count;}

int main(){try{std::cout<<"{\"fiber_definition\":\"Permute the three selected entries independently in every column, retaining all three row sums; diagonals not imposed.\",\"cases\":[";bool first=true;for(int p:{5,7,11}){std::vector<std::array<int,3>>triples;if(p<=7){for(int i=0;i<p;++i)for(int j=i+1;j<p;++j)for(int k=j+1;k<p;++k)triples.push_back({i,j,k});}else{triples={{0,1,2},{0,1,3},{0,1,5},{0,3,7},{0,5,10}};}for(auto rows:triples){auto result=fiber(p,rows);if(result.count<6||result.count%6)throw std::runtime_error("Impossible symmetry count.");if(p==5&&result.count!=brute5(rows))throw std::runtime_error("DP disagrees with full 6^5 enumeration.");if(!first)std::cout<<',';first=false;std::cout<<"{\"p\":"<<p<<",\"rows\":["<<rows[0]<<','<<rows[1]<<','<<rows[2]<<"],\"fiber_count\":"<<result.count<<",\"global_row_permutations\":6,\"nontrivial_row_partitions\":"<<result.count/6-1<<",\"largest_dp_layer\":"<<result.largest_layer<<'}';}}std::cout<<"],\"p5_crosschecked_by_full_enumeration\":true}\n";return 0;}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
