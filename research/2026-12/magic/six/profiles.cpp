// How many states merge when matching two triples of lines?
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
using P=array<int,6>;
vector<P> perms;
struct Half{P sums,main;};
using Table=map<P,vector<Half>>;
Table build(const array<P,6>& rows,int start){
    Table table;
    for(auto &b:perms)for(auto &c:perms){
        Half rec{};
        P ix={0,1,2,3,4,5},sums;
        for(int i=0;i<6;i++)sums[i]=rows[start][i]+rows[start+1][b[i]]+rows[start+2][c[i]];
        sort(ix.begin(),ix.end(),[&](int i,int j){return sums[i]!=sums[j]?sums[i]<sums[j]:i<j;});
        auto p=ix;
        if(start)reverse(p.begin(),p.end());
        for(int i=0;i<6;i++){
            int j=p[i];
            rec.sums[i]=start?111-sums[j]:sums[j];
            // Entries indexed by position in sorted profile, stored separately below.
            rec.main[i]=rows[start][j]+(rows[start+1][b[j]]<<8)+(rows[start+2][c[j]]<<16);
        }
        table[rec.sums].push_back(rec);
    }
    return table;
}
int main(int argc,char **argv){
    P p{0,1,2,3,4,5};
    do{perms.push_back(p);}while(next_permutation(p.begin(),p.end()));
    array<P,6> rows;
    set<int> seen;
    for(auto &r:rows){
        for(int &x:r){if(!(cin>>x))return 1;seen.insert(x);}
        assert(accumulate(r.begin(),r.end(),0)==111);
    }
    assert(seen.size()==36 && *seen.begin()==1 && *seen.rbegin()==36);
    bool short_run=argc==2 && string(argv[1])=="split";
    auto a=build(rows,0), b=build(rows,3);
    U sums=0,active=0,classes=0,profiles=0,distinct=0,retained=0;
    // For nondecreasing s, the permutations preserving s form its stabilizer.
    // Generate all orderings once for each distinct equality pattern.
    using Groups=vector<vector<P>>;
    map<int,Groups> cache;
    // A full transversal uses positions 0,1,2 in the first half.
    // The second uses positions 5,4,3 (reversal).
    int stamps[128*128]{},stamp=0;
    for(auto &[s,list]:a){
        int code=0;
        for(int i=1;i<6;i++)code=2*code+(s[i]!=s[i-1]);
        if(!cache.count(code)){
            map<P,vector<P>> groups;
            for(auto &order:perms){
                P t;
                for(int i=0;i<6;i++)t[i]=s[order[i]];
                groups[t].push_back(order);
            }
            for(auto &[key,g]:groups)cache[code].push_back(g);
        }
        auto &groups=cache.at(code);
        sums+=groups.size();
        auto it=b.find(s);
        bool useful=it!=b.end();
        if(useful){
            profiles++;
            active+=list.size();
            classes+=list.size()*it->second.size()*groups[0].size();
        }
        if(short_run)continue;
        for(auto &g:groups){
            ++stamp;
            for(auto &v:list)for(auto &o:g){
                auto &x=v.main;
                int d=(x[o[0]]&255)+((x[o[1]]>>8)&255)+(x[o[2]]>>16);
                int e=(x[o[5]]&255)+((x[o[4]]>>8)&255)+(x[o[3]]>>16);
                auto &last=stamps[128*d+e];
                if(last!=stamp){last=stamp;distinct++;retained+=useful;}
            }
        }
    }
    if(short_run){cout<<active<<" "<<profiles<<" "<<classes<<"\n";return 0;}
    cout<<"anchored 518400 profiles "<<a.size()<<" matched_profiles "<<profiles<<" retained_anchored "<<active<<" semimagic "<<classes
        <<" ordered 373248000 distinct_sums "<<sums<<" distinct_with_diagonals "<<distinct<<" retained_with_diagonals "<<retained<<"\n";
}
