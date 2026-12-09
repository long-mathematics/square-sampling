#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
struct Row {std::array<int,4>a;unsigned mask;};
int main(){
 std::vector<Row>rows,firstrows;
 for(int a=1;a<=16;++a)for(int b=1;b<=16;++b)for(int c=1;c<=16;++c){
  int d=34-a-b-c;if(d<1||d>16||a==b||a==c||a==d||b==c||b==d||c==d)continue;
  Row r{{a,b,c,d},(1u<<(a-1))|(1u<<(b-1))|(1u<<(c-1))|(1u<<(d-1))};rows.push_back(r);if(a<b&&b<c&&c<d)firstrows.push_back(r);
 }
 std::vector<std::array<int,4>>perms;std::array<int,4>p{0,1,2,3};do{perms.push_back(p);}while(std::next_permutation(p.begin(),p.end()));
 long count=0,without=0;std::map<int,long>hist;std::map<int,long>transhist;
 for(auto&x:firstrows)for(auto&y:rows){if(x.mask&y.mask)continue;for(auto&z:rows){if((x.mask|y.mask)&z.mask)continue;
  std::array<int,16>a;unsigned mask=x.mask|y.mask|z.mask;bool ok=true;
  for(int c=0;c<4;++c){a[c]=x.a[c];a[4+c]=y.a[c];a[8+c]=z.a[c];int v=34-x.a[c]-y.a[c]-z.a[c];if(v<1||v>16||(mask&(1u<<(v-1)))){ok=false;break;}mask|=1u<<(v-1);a[12+c]=v;}
  if(!ok)continue;++count;
  std::array<bool,24>good{};int ngood=0;
  for(int t=0;t<24;++t){int s=0;for(int r=0;r<4;++r)s+=a[4*r+perms[t][r]];good[t]=(s==34);ngood+=good[t];}
  ++transhist[ngood];if(!ngood)++without;
  int gpair=0;
  for(int t=0;t<24;++t)if(good[t])for(int u=0;u<24;++u)if(good[u]){
   std::array<int,4>inv;for(int r=0;r<4;++r)inv[perms[t][r]]=r;
   std::array<int,4>rel;for(int r=0;r<4;++r)rel[r]=inv[perms[u][r]];
   bool invol=true;for(int r=0;r<4;++r)if(rel[r]==r||rel[rel[r]]!=r)invol=false;
   if(invol)++gpair;
  }
  ++hist[8*gpair];
 }}
 std::cout<<"normalized_semimagic "<<count<<" all_semimagic "<<24*count<<" without_magic_transversal "<<24*without<<"\n";
 for(auto[k,v]:transhist)std::cout<<"magic_transversals "<<k<<" normalized_squares "<<v<<"\n";
 for(auto[k,v]:hist)std::cout<<"magic_squares_per_row_column_orbit "<<k<<" orbit_count "<<v/24<<" normalized_squares "<<v<<"\n";
}
