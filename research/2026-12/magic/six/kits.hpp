#pragma once
#include <bits/stdc++.h>
using namespace std;
using U = uint64_t;
using Row = array<int,6>;
using Kit = array<int,3>;
vector<Row> blocks, perms;
vector<Kit> kits;
void generate(){
    Row p{0,1,2,3,4,5};
    do{perms.push_back(p);}while(next_permutation(p.begin(),p.end()));
    vector<vector<int>> by(18);
    vector<vector<int>> ids(1<<18);
    vector<int> masks;
    Row a;
    auto dfs=[&](auto&& self,int start,int i,int sum,int mask)->void{
        if(i==6){
            if(sum!=111)return;
            int j=blocks.size();
            blocks.push_back(a);masks.push_back(mask);
            by[__builtin_ctz(mask)].push_back(j);
            ids[mask].push_back(j);
            return;
        }
        for(int x=start;x<=18-(5-i);x++)for(int flip=0;flip<=(i!=0);flip++){
            a[i]=flip?37-x:x;
            self(self,x+1,i+1,sum+a[i],mask|(1<<(x-1)));
        }
    };
    dfs(dfs,1,0,0,0);
    for(int i:by[0]){
        int rem=((1<<18)-1)^masks[i];
        for(int j:by[__builtin_ctz(rem)])if((rem&masks[j])==masks[j])
            for(int k:ids[rem^masks[j]])kits.push_back({i,j,k});
    }
    assert(blocks.size()==8729 && kits.size()==285824);
}
