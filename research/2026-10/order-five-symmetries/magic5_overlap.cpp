#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
struct Row { array<uint8_t,5> a; };
static vector<Row> rows[4096];
int pairid(int x){ return (x<13?x:26-x)-1; }
int main(){
  constexpr int FULL=(1<<12)-1;
  // Each row is a 5-tuple of distinct complement pairs and sum 65.
  uint64_t nr=0;
  for(int a=1;a<=25;a++) if(a!=13)
  for(int b=1;b<=25;b++) if(b!=13 && pairid(b)!=pairid(a))
  for(int c=1;c<=25;c++) if(c!=13 && pairid(c)!=pairid(a) && pairid(c)!=pairid(b))
  for(int d=1;d<=25;d++) if(d!=13 && pairid(d)!=pairid(a) && pairid(d)!=pairid(b) && pairid(d)!=pairid(c)){
    int e=65-a-b-c-d;
    if(e<1||e>25||e==13)continue;
    int k=pairid(e);
    int mask=(1<<pairid(a))|(1<<pairid(b))|(1<<pairid(c))|(1<<pairid(d));
    if(mask&(1<<k))continue;
    mask|=1<<k;
    rows[mask].push_back({{(uint8_t)a,(uint8_t)b,(uint8_t)c,(uint8_t)d,(uint8_t)e}});
    nr++;
  }
  // All p with p*r=s*p, all q with q*r=t*q.
  array<int,5> s={1,0,2,4,3}, t={3,4,2,0,1}, r={4,3,2,1,0};
  vector<array<int,5>> invp,invq;
  array<int,5> p={0,1,2,3,4};
  do{
    bool okS=true,okT=true;
    for(int i=0;i<5;i++){
      if(p[r[i]]!=s[p[i]])okS=false;
      if(p[r[i]]!=t[p[i]])okT=false;
    }
    if(okS||okT){
      array<int,5> v;
      for(int i=0;i<5;i++)v[p[i]]=i;
      if(okS)invp.push_back(v);
      if(okT)invq.push_back(v);
    }
  }while(next_permutation(p.begin(),p.end()));
  assert(invp.size()==8&&invq.size()==8);
  uint64_t associated=0, hit=0;
  array<uint8_t,25> A;
  for(int m1=0;m1<4096;m1++)if(!rows[m1].empty()){
    int complement=FULL^m1;
    for(int pair_a=0;pair_a<12;pair_a++)if(complement&(1<<pair_a))
    for(int pair_b=pair_a+1;pair_b<12;pair_b++)if(complement&(1<<pair_b)){
      int m2=complement^(1<<pair_a)^(1<<pair_b);
      // m2 has exactly five complement pairs. They are used by second row.
      if(rows[m2].empty())continue;
      for(const auto& x:rows[m1])for(const auto& y:rows[m2]){
        int z1=13-x.a[0]-y.a[0]+x.a[4]+y.a[4];
        int z2=13-x.a[1]-y.a[1]+x.a[3]+y.a[3];
        if(z1<1||z1>25||z1==13||z2<1||z2>25||z2==13)continue;
        if(pairid(z1)==pairid(z2))continue;
        if(((1<<pairid(z1))|(1<<pairid(z2)))!=((1<<pair_a)|(1<<pair_b)))continue;
        // The rows plus their reversal-complements form exactly a normal magic square.
        associated++;
        for(int j=0;j<5;j++){
          A[j]=x.a[j]; A[5+j]=y.a[j];
          A[15+j]=26-y.a[4-j]; A[20+j]=26-x.a[4-j];
        }
        A[10]=z1; A[11]=z2; A[12]=13; A[13]=26-z2; A[14]=26-z1;
        // For each of 8x8 bijections R-associated --> U-semimagic,
        // count whenever the main diagonal has sum 65.
        for(const auto& ip:invp)for(const auto& iq:invq){
          int diagonal=0;
          for(int i=0;i<5;i++)diagonal+=A[5*ip[i]+iq[i]];
          if(diagonal==65)hit++;
        }
      }
    }
  }
  cerr << "row_tuples="<<nr<<"; assoc="<<associated<<"; diagonal_hits="<<hit<<"\n";
  if(associated!=388352){cerr<<"FAIL associated validation\n";return 1;}
  if(hit%64!=0){cerr<<"FAIL doublecount check\n";return 1;}
  uint64_t H=hit/64;
  uint64_t sumfix=3*associated+2*H;
  uint64_t all=2202441792ULL;
  if((all+sumfix)%64){cerr<<"FAIL Burnside integrality\n";return 1;}
  cout<<"F_R=F_S=F_T="<<associated<<"\n";
  cout<<"F_U=F_V="<<H<<"\n";
  cout<<"Fsum="<<sumfix<<"\n";
  cout<<"Full 64-group orbits="<<(all+sumfix)/64<<"\n";
  cout<<"Exceptional 32-group orbits="<<sumfix/32<<"\n";
}
