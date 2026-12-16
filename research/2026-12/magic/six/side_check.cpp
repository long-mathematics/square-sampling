// Check with the two actual side sums, labeled corners, unrestricted signs.
// Process positive magnitudes in increasing order. Unlike borders.cpp,
// the feasibility tests here remember the exact number of entries per side.
#include <bits/stdc++.h>
using namespace std;
using W=__uint128_t;
constexpr int O=24576;
using Bits=bitset<2*O>;
using Key=uint64_t;
Key key(int a,int b,int aCount,int bCount,int flags){
    return (Key(a+O)<<32)|(Key(b+O)<<16)|(aCount<<10)|(bCount<<4)|flags;
}
W check(int n){
    int N=2*n-2;
    vector<vector<Bits>> possible(N+1,vector<Bits>(n+1));
    possible[0][0].set(O);
    for(int i=1;i<=N;i++){
        int z=n*n+1-2*i;
        possible[i][0].set(O);
        for(int k=1;k<=n;k++){
            auto &r=possible[i-1][k-1];
            possible[i][k]=possible[i-1][k]|(r<<z)|(r>>z);
        }
    }
    unordered_map<Key,W> cur,tmp;
    cur[key(0,0,0,0,0)]=1;
    for(int i=N;i>=1;i--){
        int z=n*n+1-2*i;
        tmp.clear();
        auto add=[&](int a,int b,int x,int y,int mask,W w){
            if(x>n||y>n||x-popcount(unsigned(mask))>n-2||y-popcount(unsigned(mask))>n-2)return;
            if(!possible[i-1][n-x][O-a]||!possible[i-1][n-y][O-b])return;
            tmp[key(a,b,x,y,mask)]+=w;
        };
        for(auto [bits,w]:cur){
            int a=int(bits>>32)-O,b=int((bits>>16)&65535)-O;
            int mask=bits&3,x=(bits>>10)&63,y=(bits>>4)&63;
            for(int s:{-z,z}){
                add(a+s,b,x+1,y,mask,w);
                add(a,b+s,x,y+1,mask,w);
                if(!(mask&1))add(a+s,b+s,x+1,y+1,mask|1,w);
                if(!(mask&2))add(a+s,b-s,x+1,y+1,mask|2,w);
            }
        }
        cur.swap(tmp);
    }
    auto a=cur[key(0,0,n,n,3)];
    assert(a%8==0);
    return a/8;
}
int main(int argc,char**argv){
    int maxN=argc>1?stoi(argv[1]):19;
    assert(maxN>=3 && maxN<=22);
    #pragma omp parallel for schedule(dynamic)
    for(int n=maxN;n>=3;n--){
        auto v=check(n);
        string s;
        do{s+=char('0'+v%10);v/=10;}while(v);
        reverse(s.begin(),s.end());
        #pragma omp critical
        cout<<n<<" "<<s<<endl;
    }
}
