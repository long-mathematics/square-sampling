// Recount low representative masks without reading any published counts.
// For separate extreme lines R36 > C36 chooses the axis.
// Otherwise the line with both extremes is a row.
#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std;
using U=uint64_t;
using Board=array<unsigned char,36>;
using Line=array<int,6>;
constexpr U full=(1ULL<<36)-1;
int take(U &m){int i=countr_zero(m);m&=m-1;return i+1;}
int entry(U m){assert(popcount(m)==1);return take(m);}
U rev(U m){U r=0;while(m)r|=1ULL<<(36-take(m));return r;}
vector<U> blocks,tops;
vector<Line> perms;
vector<pair<int,int>> edges;
void init(){
    auto gen=[](auto&& self,int n,int high,int sum,U mask)->void{
        if(n==0){
            if(!sum){
                blocks.push_back(mask);
                if(mask>>35 && rev(mask)<=mask)tops.push_back(mask);
            }
            return;
        }
        for(int x=n;x<=high && x<=sum;x++)self(self,n-1,x-1,sum-x,mask|(1ULL<<(x-1)));
    };
    gen(gen,6,36,111,0);
    assert(blocks.size()==32134 && tops.size()==4329 && is_sorted(tops.begin(),tops.end()));
    Line p{0,1,2,3,4,5};
    do{perms.push_back(p);}while(next_permutation(p.begin(),p.end()));
    for(int i=0;i<720;i++)for(int j=0;j<i;j++){
        int t[6];bool ok=true;
        for(int k=0;k<6;k++)t[perms[i][k]]=perms[j][k];
        for(int k=0;k<6;k++)if(t[k]==k||t[t[k]]!=k)ok=false;
        if(ok)edges.emplace_back(i,j);
    }
    assert(edges.size()==5400);
}
struct Counter{
    U classes=0,total=0,rows=0;
    int filled=0;
    Board batch[32];
    void flush(){
        if(!filled)return;
        alignas(32) unsigned char v[36][32]{};
        for(int i=0;i<filled;i++)for(int j=0;j<36;j++)v[j][i]=batch[i][j];
        auto load=[&](int x){return _mm256_load_si256((__m256i*)v[x]);};
        uint32_t valid[720];
        for(int i=0;i<720;i++){
            auto &p=perms[i];
            auto a=_mm256_add_epi8(load(p[0]),load(6+p[1]));
            auto b=_mm256_add_epi8(load(12+p[2]),load(18+p[3]));
            auto c=_mm256_add_epi8(load(24+p[4]),load(30+p[5]));
            auto s=_mm256_add_epi8(_mm256_add_epi8(a,b),c);
            valid[i]=_mm256_movemask_epi8(_mm256_cmpeq_epi8(s,_mm256_set1_epi8(111)));
        }
        int sum=0;
        for(auto [i,j]:edges)sum+=popcount(valid[i]&valid[j]);
        total+=sum;
        filled=0;
    }
    void push(const Board &b){
        batch[filled++]=b;classes++;
        if(filled==32)flush();
    }
};
struct Task{
    U r,c,u,v;
    int rank,weight;
};
// Each row after the first two is named by its entry in column 36.
// Each free column is named by its entry in row 36.
void solve(Task s,Counter &cnt,Counter &overlap){
    auto [r,c,u,v,rank,weight]=s;
    U interior=full^(r|c|u|v);
    assert(popcount(interior)==16);
    Board b{};
    b[0]=36;b[1]=entry(r&v);b[6]=entry(u&c);b[7]=entry(u&v);
    U X=c&~(r|u),Y=v&~(r|u),Z=r&~(c|v),W=u&~(c|v);
    int y[4],w[4];
    for(int i=0;i<4;i++){
        b[6*(2+i)]=take(X);b[2+i]=take(Z);
        y[i]=take(Y);w[i]=take(W);
    }
    struct Choice{U mask;int value;};
    vector<Choice> possible[4];
    for(auto mask:blocks)if(popcount(mask&interior)==4){
        for(int i=0;i<4;i++)if(mask>>(b[6*(i+2)]-1)&1)
            for(int j=0;j<4;j++)if(mask>>(y[j]-1)&1)
                possible[i].push_back({(mask&interior)|(1ULL<<(y[j]-1)),y[j]});
    }
    struct Col{int mask;int val[5];};
    // Last row is forced. For each initial 3-row choice build the possible
    // free columns from the required last entry, then cover by four of them.
    vector<Col> cand[4];
    int table[4][4],pos[160]{};
    // The complementary family is possible only with both extremes
    // on one row and two mutually complementary extreme columns.
    bool possible_shared=(r&1)&&rev(c)==v&&rev(r)==r&&rev(u)==u;
    auto complete=[&](){
        bool shared=possible_shared;
        if(shared){
            for(int i=0;i<4;i++){
                shared &= b[6*(2+i)]+b[6*(2+i)+1]==37;
                for(int j=0;j<2;j++)shared &= table[i][j]+table[i][3-j]==37;
            }
        }
        cnt.rows++;
        for(auto &a:cand)a.clear();
        for(int k=0;k<4;k++)pos[table[3][k]]=1<<(12+k);
        for(int i=0;i<3;i++)for(int j=0;j<4;j++){
            int target=111-b[2+i]-w[j];
            for(int a=0;a<4;a++)for(int d=0;d<4;d++){
                int left=target-table[0][a]-table[1][d];
                for(int e=0;e<4;e++){
                    int last=left-table[2][e];
                    if(last>0&&pos[last]){
                        int m=(1<<a)|(16<<d)|(256<<e)|pos[last]|(65536<<j);
                        cand[i].push_back({m,{w[j],table[0][a],table[1][d],table[2][e],last}});
                    }
                }
            }
        }
        for(int k=0;k<4;k++)pos[table[3][k]]=0;
        auto setcol=[&](int j,const Col &x){
            for(int a=0;a<5;a++)b[6*(a+1)+j+2]=x.val[a];
        };
        for(auto &a:cand[0])for(auto &d:cand[1])if(!(a.mask&d.mask)){
            int used=a.mask|d.mask;
            for(auto &e:cand[2])if(!(used&e.mask)){
                int all=used|e.mask;
                setcol(0,a);setcol(1,d);setcol(2,e);
                b[11]=w[countr_zero(unsigned((~all>>16)&15))];
                for(int j=0;j<4;j++)b[6*(j+2)+5]=table[j][countr_zero(unsigned((~all>>(4*j))&15))];
                cnt.push(b);
                if(shared){
                    bool match=true;
                    for(int j=2;j<6;j++){
                        int k=2;
                        while(k<6&&b[j]+b[k]!=37)k++;
                        if(k==6){match=false;break;}
                        for(int i=1;i<6;i++)match&=b[6*i+j]+b[6*i+k]==37;
                    }
                    if(match)overlap.push(b);
                }
            }
        }
    };
    auto visit=[&](auto&& self,int i,U rem)->void{
        if(i==3){
             // remaining row uses the last label in column 1
            b[31]=entry(rem&~interior);
            U z=rem&interior;
            for(int j=0;j<4;j++)table[3][j]=take(z);
            complete();return;
        }
        for(auto [m,t]:possible[i])if((m&rem)==m){
            b[6*(2+i)+1]=t;
            U z=m&interior;
            for(int j=0;j<4;j++)table[i][j]=take(z);
            self(self,i+1,rem^m);
        }
    };
    visit(visit,0,interior|(v&~(r|u)));
    cnt.flush();overlap.flush();
}
int main(int argc,char **argv){
    if(argc!=3)throw runtime_error("pass FIRST LAST inclusive zero-based ranks");
    init();
    int first=stoi(argv[1]),last=stoi(argv[2]);
    if(first<0||last<first||last>=int(tops.size()))throw runtime_error("ranks");
    vector<pair<U,U>> pairs;
    vector<Task> tasks;
    for(int i=0;i<=last;i++){
        U r=tops[i];
        if(r&1)continue;
        // Include every disjoint-axis pair at this level before pairing with complements.
        int start=pairs.size();
        for(int j=0;j<i;j++)if(!(tops[j]&1)&&popcount(r&tops[j])==1)pairs.emplace_back(r,tops[j]);
        if(i<first)continue;
        for(int j=start;j<int(pairs.size());j++){
            auto [a,c]=pairs[j];
            for(int k=0;k<=j;k++)for(int flip=0;flip<2;flip++){
                auto [x,y]=pairs[k];
                U u=rev(flip?y:x),v=rev(flip?x:y);
                if(!(a&u)&&!(c&v)&&popcount(c&u)==1&&popcount(a&v)==1)
                    tasks.push_back({a,c,u,v,i,j==k?1:2});
            }
        }
    }
    // If 1 and 36 share a row, take the extra row meeting C36 at
    // its least other label. Only the three extreme lines enter the rank.
    U bound=tops[last];
    for(U r:blocks)if((r&1)&&(r>>35)&&r<=bound&&rev(r)<=bound)
    for(U c:tops)if(c<=bound&&popcount(r&c)==1)
    for(U d:tops)if(d<=bound&&popcount(r&rev(d))==1&&!(c&rev(d))){
        U v=rev(d);
        auto x=tuple(r,c,d),y=tuple(rev(r),d,c);
        if(x<y)continue;
        int rank=lower_bound(tops.begin(),tops.end(),max({r,rev(r),c,d}))-tops.begin();
        if(rank<first)continue;
        U need=c&-c;
        for(U u:blocks)if((need&u)&&!(r&u)&&popcount(c&u)==1&&popcount(v&u)==1)
            tasks.push_back({r,c,u,v,rank,1+(x!=y)});
    }
    vector<Counter> out(tasks.size()),common(tasks.size());
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<int(tasks.size());i++)solve(tasks[i],out[i],common[i]);
    cout<<"rank mask jobs row_covers classes pairs shared_classes shared_pairs\n";
    for(int i=first;i<=last;i++){
        U count=0,rows=0,classes=0,total=0,cs=0,ct=0;
        for(size_t j=0;j<tasks.size();j++)if(tasks[j].rank==i){
            auto w=tasks[j].weight;
            count++;rows+=out[j].rows*w;classes+=out[j].classes*w;total+=out[j].total*w;
            cs+=common[j].classes*w;ct+=common[j].total*w;
        }
        cout<<i<<" "<<hex<<tops[i]<<dec<<" "<<count<<" "<<rows<<" "<<classes<<" "<<total<<" "<<cs<<" "<<ct<<"\n";
    }
}
