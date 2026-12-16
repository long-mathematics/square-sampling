// Count reduced borders by two signed sums with projection pruning.
#include <bits/stdc++.h>
using namespace std;
using U = __uint128_t;
using Key = uint64_t;
constexpr int off=32768;
Key pack(int a,int b,int c,int t){
    assert(abs(a)<off&&abs(b)<off);
    return (Key(a+off)<<32)|(Key(b+off)<<16)|(c<<8)|t;
}
U count_borders(int n){
    int m=n-2, end=2*m+2;
    // can[i][c][side] stores possible remaining contributions to one coordinate
    // from positions i+1 through end when c corners have been placed.
    using Set=bitset<2*off>;
    vector<array<array<Set,2>,3>> can(end+1);
    for(int s:{0,1})can[end][2][s].set(off);
    for(int i=end;i>0;i--){
        int z=n*n+1-2*i;
        for(int c=0;c<3;c++)for(int s:{0,1}){
            auto &v=can[i][c][s];
            can[i-1][c][s]=(v<<z)|(v>>z);
            if(c<2)can[i-1][c][s]|=(can[i][c+1][s]<<(c==s?2*z:0));
        }
    }
    unordered_map<Key,U> dp,next;
    dp[pack(0,0,0,0)]=1;
    for(int i=1;i<=end;i++){
        int z=n*n+1-2*i;
        next.clear();
        auto add=[&](int a,int b,int c,int t,U val){
            if(t>m||i-c-t>m)return;
            if(!can[i][c][0][off-a]||!can[i][c][1][off-b])return;
            auto &old=next[pack(a,b,c,t)];
            if(old>~U(0)-val)throw overflow_error("count");
            old+=val;
        };
        for(auto [k,val]:dp){
            int a=int(k>>32)-off,b=int((k>>16)&65535)-off;
            int c=(k>>8)&255,t=k&255;
            if(c==0)add(a+2*z,b,1,t,val);
            if(c==1)add(a,b+2*z,2,t,val);
            for(int e:{-z,z}){
                add(a+e,b+e,c,t+1,val);
                add(a+e,b-e,c,t,val);
            }
        }
        dp.swap(next);
    }
    return dp[pack(0,0,2,m)];
}
int main(int argc,char **argv){
    int limit=argc==2?stoi(argv[1]):18;
    if(limit<3||limit>22)throw runtime_error("use 3..22");
    vector<string> result(limit+1);
    #pragma omp parallel for schedule(dynamic)
    for(int n=limit;n>=3;n--){
        U v=count_borders(n);
        string s;
        do{s+=char('0'+v%10);v/=10;}while(v);
        reverse(s.begin(),s.end());
        result[n]=s;
    }
    for(int n=3;n<=limit;n++)cout<<n<<" "<<result[n]<<endl;
}
