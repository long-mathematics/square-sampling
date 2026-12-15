// C++17. Count ordered factorizations of K minus two specified matchings.
#include <iostream>
#include <unordered_map>
#include <cassert>
#include <algorithm>
#include <array>
#include <cstdint>
#include <string>
using namespace std;
using U=uint64_t;
using A=array<int,8>;
int n;
unordered_map<U,U> memo;
// Encode an isomorphic board. At each step the previous rows have split
// columns into ordered classes. In each class put the zeros first, then
// the ones. Minimize the resulting next row, breaking ties by recursion.
// Equal keys imply identical relabeled boards even with repeated rows.
U key(A a,int k,const A& groups,int m){
    if(!k)return 0;
    int best=256,choices=0;
    for(int i=0;i<k;i++){
        int code=0;
        for(int j=0;j<m;j++)
            code=(code<<__builtin_popcount(groups[j]))+((1<<__builtin_popcount(groups[j]&a[i]))-1);
        if(code<best){best=code;choices=0;}
        if(code==best)choices|=1<<i;
    }
    U suffix=~U(0);
    bool tried[256]={};
    while(choices){
        int i=__builtin_ctz(choices);choices&=choices-1;
        int row=a[i];
        if(tried[row])continue;
        tried[row]=true;
        A next={};int p=0;
        for(int j=0;j<m;j++){
            int u=groups[j]&~row,v=groups[j]&row;
            if(u)next[p++]=u;
            if(v)next[p++]=v;
        }
        swap(a[i],a[k-1]);
        suffix=min(suffix,key(a,k-1,next,p));
        swap(a[i],a[k-1]);
    }
    return (U(best)<<(8*(k-1)))|suffix;
}
U count_board(A a);
U matchings(A &a,int i,int used){
    if(i==n)return count_board(a);
    U sum=0;
    for(int mask=a[i]&~used;mask;mask&=mask-1){
        int x=mask&-mask;
        a[i]^=x;sum+=matchings(a,i+1,used|x);a[i]^=x;
    }
    return sum;
}
U count_board(A a){
    int d=__builtin_popcount(a[0]);
    if(d==1)return 1;
    if(d==2){ // Each component is a cycle with two alternating colorings.
        int left=(1<<n)-1;U ways=1;
        while(left){
            int b=left&-left;
            for(int old=0;old!=b;){
                old=b;for(int i=0;i<n;i++)if(b&a[i])b|=a[i];
            }
            left&=~b;ways*=2;
        }
        return ways;
    }
    U id=key(a,n,A{(1<<n)-1},1);
    auto it=memo.find(id);if(it!=memo.end())return it->second;
    U c=matchings(a,0,0);
    memo[id]=c;return c;
}
void parts(int i,int mx,A a,string typ){
    if(i==n){cout<<n<<" "<<typ<<" "<<count_board(a)<<endl;return;}
    for(int l=min(n-i,mx);l>=2;l--){
        for(int j=0;j<l;j++)a[i+j]=((1<<n)-1)^(1<<(i+j))^(1<<(i+(j+1)%l));
        parts(i+l,l,a,typ+to_string(l));
    }
}
int main(){for(n=3;n<=8;n++){memo.clear();parts(0,n,A{},"");}}
