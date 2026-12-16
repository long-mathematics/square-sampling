// All rows fixed by complementation. Count whole families by convolution.
#include "kits.hpp"
struct Hist {
    // base 256 separates signed coordinates even after adding two keys.
    static constexpr int mid=128*257;
    vector<pair<int,int>> sparse;
    array<unsigned short,256*256> dense{};
    void create(const Row &a,bool shared){
        for(auto &p:perms){
            int x=a[p[0]]-a[p[1]];
            int y=shared?-x:a[p[2]]-a[p[3]];
            int d=x*256+y;
            if(!dense[mid+d]++)sparse.emplace_back(d,0);
        }
        for(auto &[key,v]:sparse)v=dense[mid+key];
    }
};
U join(const Hist &a,const Hist &b,const Hist &c){
    U total=0;
    for(auto [i,v]:a.sparse){
        auto base=c.dense.data()+Hist::mid-i;
        unsigned s=0;
        for(auto [j,w]:b.sparse)s+=w*base[-j];
        total+=v*s;
    }
    return total;
}
int main(int argc,char **argv){
    generate();
    int limit=argc>=2?stoi(argv[1]):kits.size();
    int start=argc==3?stoi(argv[2]):0;
    assert(start>=0&&start<limit);
    assert(limit>=1&&limit<=int(kits.size()));
    // Dense tables use an index divisible by 256. Only the central region is touched.
    deque<Hist> same,diff;
    vector<int> index(blocks.size(),-1);
    set<int> used;
    for(int j=start;j<limit;j++)for(int i:kits[j])used.insert(i);
    for(int i:used){
        index[i]=same.size();
        same.emplace_back().create(blocks[i],true);
        diff.emplace_back().create(blocks[i],false);
    }
    U three=0,one=0,zero=0;
    #pragma omp parallel for reduction(+:three,one,zero) schedule(dynamic,32)
    for(int n=start;n<limit;n++){
        auto [u,v,w]=kits[n];
        int i=index[u],j=index[v],k=index[w];
        U a=join(same[i],same[j],same[k]);
        U b=join(same[i],diff[j],diff[k])+join(same[j],diff[k],diff[i])+join(same[k],diff[i],diff[j]);
        U c=join(diff[i],diff[j],diff[k]);
        three+=a;one+=2*b;zero+=8*c;
    }
    U pairs=(three+one+zero)/2;
    cout<<"kits "<<(limit-start)<<" classes "<<(limit-start)*518400ULL<<" ordered_3 "<<three<<" ordered_1 "<<one
        <<" ordered_0 "<<zero<<" edges "<<pairs<<" labeled "<<96*pairs<<" oeis_both_axes "<<24*pairs<<"\n";
}
