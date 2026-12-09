// Exact enumeration of regular binary arrays and their mean permanents.
// Build: g++ -std=c++17 -O3 regular_array_means.cpp -o regular_array_means
// Run: ./regular_array_means MAX_N   (default 9; larger cases are expensive)
// Counts use arbitrary precision.  No random sampling is used.
// A forbidden diagonal is counted by simultaneously choosing its column
// permutation; this counts pairs (A,M) with M a perfect matching of A's
// complement.  Thus the count divided by N_{n,d} is m_{n,n-d}.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <iomanip>
#include <unordered_map>
#include <vector>
// Only nonnegative addition and multiplication by a small integer are needed.
// Base-1e9 limbs keep the implementation standalone.
struct cpp_int {
    static constexpr uint64_t base=1000000000;
    std::vector<uint32_t> limb;
    cpp_int(uint64_t x=0){do{limb.push_back(x%base);x/=base;}while(x);}
    cpp_int& operator+=(const cpp_int& b){
        limb.resize(std::max(limb.size(),b.limb.size()),0);uint64_t carry=0;
        for(size_t i=0;i<limb.size();i++){
            uint64_t s=uint64_t(limb[i])+(i<b.limb.size()?b.limb[i]:0)+carry;
            limb[i]=s%base;carry=s/base;
        }
        if(carry)limb.push_back(carry);return *this;
    }
    cpp_int& operator*=(uint64_t k){
        uint64_t carry=0;
        for(auto& a:limb){uint64_t s=uint64_t(a)*k+carry;a=s%base;carry=s/base;}
        while(carry){limb.push_back(carry%base);carry/=base;}
        while(limb.size()>1&&limb.back()==0)limb.pop_back();return *this;
    }
    friend cpp_int operator*(uint64_t k,cpp_int a){a*=k;return a;}
    friend std::ostream& operator<<(std::ostream& out,const cpp_int& a){
        out<<a.limb.back();for(int i=int(a.limb.size())-2;i>=0;i--)out<<std::setw(9)<<std::setfill('0')<<a.limb[i];
        return out;
    }
};
using Hist=std::array<int,16>;
struct Key { uint64_t a,b; bool operator==(const Key& k)const{return a==k.a&&b==k.b;} };
struct Hash { size_t operator()(const Key& k)const{uint64_t x=k.a+0x9e3779b97f4a7c15ULL*(k.b+1);x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);} };
int n,d;
uint64_t choose_[16][16];
std::unordered_map<uint64_t,cpp_int> memo_plain;
std::unordered_map<Key,cpp_int,Hash> memo_marked;
uint64_t pack(const Hist& h){uint64_t z=0;for(int j=0;j<=d;j++)z|=uint64_t(h[j])<<(4*j);return z;}

cpp_int plain(const Hist& h) {
    int mass=0;for(int j=1;j<=d;j++)mass+=j*h[j];
    if(!mass)return 1;
    int rows=mass/d;
    for(int j=rows+1;j<=d;j++)if(h[j])return 0;
    uint64_t key=pack(h);auto it=memo_plain.find(key);if(it!=memo_plain.end())return it->second;
    cpp_int total=0; Hist next=h;
    std::function<void(int,int,uint64_t)> rec=[&](int j,int rem,uint64_t ways){
        if(j>d){if(!rem)total+=ways*plain(next);return;}
        int lo=(j==rows)?h[j]:0;
        int hi=std::min(h[j],rem);
        for(int t=lo;t<=hi;t++){
            next[j]-=t;next[j-1]+=t;
            rec(j+1,rem-t,ways*choose_[h[j]][t]);
            next[j]+=t;next[j-1]-=t;
        }
    };
    rec(1,d,1);memo_plain.emplace(key,total);return total;
}

cpp_int marked(const Hist& past,const Hist& future) {
    int rows=0;for(int j=0;j<=d;j++)rows+=future[j];
    if(!rows)return 1; // Every row has used d edges, so remaining mass is zero.
    for(int j=rows+1;j<=d;j++)if(past[j]+future[j])return 0;
    Key key{pack(past),pack(future)};auto it=memo_marked.find(key);if(it!=memo_marked.end())return it->second;
    cpp_int total=0;
    for(int diag=0;diag<=d;diag++){
        if(!future[diag]||diag>=rows)continue; // The pinned zero cannot be filled now.
        Hist fp=future,pp=past;fp[diag]--;
        Hist fn=fp,pn=pp;pn[diag]++;
        std::function<void(int,int,uint64_t)> rec=[&](int j,int rem,uint64_t ways){
            if(j>d){if(!rem)total+=ways*marked(pn,fn);return;}
            int xlo=(j==rows)?pp[j]:0;
            int ylo=(j==rows)?fp[j]:0;
            for(int x=xlo;x<=std::min(pp[j],rem);x++){
                pn[j]-=x;pn[j-1]+=x;
                for(int y=ylo;y<=std::min(fp[j],rem-x);y++){
                    fn[j]-=y;fn[j-1]+=y;
                    rec(j+1,rem-x-y,ways*choose_[pp[j]][x]*choose_[fp[j]][y]);
                    fn[j]+=y;fn[j-1]-=y;
                }
                pn[j]+=x;pn[j-1]-=x;
            }
        };
        rec(1,d,future[diag]);
    }
    memo_marked.emplace(key,total);return total;
}

int main(int argc,char**argv){
    int maxn=argc>1?std::atoi(argv[1]):9;
    if(maxn<1||maxn>15){std::cerr<<"MAX_N must be in 1..15 (4-bit histograms).\n";return 2;}
    for(int i=0;i<=15;i++){choose_[i][0]=choose_[i][i]=1;for(int j=1;j<i;j++)choose_[i][j]=choose_[i-1][j-1]+choose_[i-1][j];}
    std::cout<<"n\tdegree\tregular_count\tmarked_complement_count\tmarked_states\tseconds\n";
    for(n=1;n<=maxn;n++)for(d=0;d<=n/2;d++){
        auto start=std::chrono::steady_clock::now();
        cpp_int N,Q;
        if(d==0){N=1;Q=1;for(int i=1;i<=n;i++)Q*=i;}
        else{
            memo_plain.clear();memo_marked.clear();Hist h{},zero{};h[d]=n;
            N=plain(h);Q=marked(zero,h);
        }
        double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout<<n<<'\t'<<d<<'\t'<<N<<'\t'<<Q<<'\t'<<(d?memo_marked.size():0)<<'\t'<<sec<<std::endl;
    }
}
