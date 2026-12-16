// Count all reorderings of every class reached by independent permutations
// of the two affine digits. Two traversals over the same compatibility graph.
#include <bits/stdc++.h>
using namespace std;
using P = array<int,7>;
using U = uint64_t;
using Clock = chrono::steady_clock;
int main(int argc,char **argv){
    if(argc!=2)throw runtime_error("usage: digits 5|7");
    int p=stoi(argv[1]);
    if(p!=5&&p!=7)throw runtime_error("choose order five or seven");
    int m=p/2, center=p*m;
    P perm{};
    iota(perm.begin(),perm.end(),0);
    vector<P> lines,high,low;
    do{
        lines.push_back(perm);
        if(perm[0]==0){
            low.push_back(perm);
            if(perm[1]==1)high.push_back(perm);
        }
    }while(next_permutation(perm.begin(),perm.begin()+p));
    int n=lines.size();
    vector<vector<int>> earlier(n);
    int pairs=0;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        P t{};
        int fixed=0;
        for(int r=0;r<p;r++){
            t[lines[i][r]]=lines[j][r];
            fixed+=lines[i][r]==lines[j][r];
        }
        if(fixed!=1)continue;
        bool ok=true;
        for(int x=0;x<p;x++)if(t[t[x]]!=x)ok=false;
        if(ok){earlier[i].push_back(j);pairs++;}
    }
    // For each transversal, cache digit-sum deviations for every relabeling.
    // Both summation orders below share the tables and compatible pairs.
    vector<vector<int8_t>> h(n),l(n);
    for(int i=0;i<n;i++){
        auto fill=[&](const vector<P>& maps,int slope,vector<int8_t>& out){
            for(const auto& f:maps){
                int sum=-center;
                for(int r=0;r<p;r++)sum+=f[(r+slope*lines[i][r])%p];
                out.push_back(sum);
            }
        };
        fill(high,2,h[i]);
        fill(low,3,l[i]);
    }
    auto start=Clock::now();
    U batch=0;
    // A low digit deviation must be divisible by p. Divide and negate
    // to match the high digit deviation in [-m,m] on each diagonal.
    for(int i=0;i<n;i++)for(int j:earlier[i]){
        int freq[7][7]{};
        for(size_t a=0;a<high.size();a++){
            int x=m+h[i][a], y=m+h[j][a];
            if(x>=0&&x<p&&y>=0&&y<p)freq[x][y]++;
        }
        for(size_t b=0;b<low.size();b++){
            int x=l[i][b], y=l[j][b];
            if(x%p==0&&y%p==0)batch+=freq[m-x/p][m-y/p];
        }
    }
    auto split=Clock::now();
    U direct=0,minimum=UINT64_MAX,maximum=0;
    vector<bool> valid(n);
    for(size_t a=0;a<high.size();a++)for(size_t b=0;b<low.size();b++){
        U count=0;
        for(int i=0;i<n;i++){
            valid[i]=p*h[i][a]+l[i][b]==0;
            if(valid[i])for(int j:earlier[i])count+=valid[j];
        }
        assert(count);
        if(!a&&!b)cout<<"base_edges "<<count<<"\n";
        direct+=count;
        minimum=min(minimum,count);
        maximum=max(maximum,count);
    }
    auto end=Clock::now();
    assert(batch==direct);
    U factor=2;
    for(int j=1;j<=m;j++)factor*=2*j;
    cout<<"order "<<p<<" classes "<<high.size()*low.size()<<" pairs "<<pairs<<" edges "<<batch
        <<" min "<<minimum<<" max "<<maximum<<" labeled "<<batch*factor<<"\n";
    cerr<<"batch "<<chrono::duration<double>(split-start).count()
        <<" direct "<<chrono::duration<double>(end-split).count()<<"\n";
}
