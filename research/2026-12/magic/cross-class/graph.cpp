// Join directed incidences (R,C) and (R,D) by the number of changed blocks.
// The involution i -> i^1 transposes a class. Use local spanning forests.
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct DSU{
 vector<int> p;
 DSU(int n):p(n,-1){}
 int root(int x){return p[x]<0?x:p[x]=root(p[x]);}
 bool join(int x,int y){
   x=root(x);y=root(y);
   if(x==y)return false;
   if(p[x]>p[y])swap(x,y);
   p[x]+=p[y];p[y]=x;
   return true;
 }
};
struct Arc{U key;int id;};
vector<U> key;
vector<unsigned char> multiplicity;
void stats(DSU& g,string name){
 U comps=0,iso=0,big=0,index=0,mg=0;
 for(int i=0;i<(int)g.p.size();i++)if(g.p[i]<0){
    comps++;iso+=g.p[i]==-1;
    if(U(-g.p[i])>big){big=-g.p[i];index=i;}
 }
 for(int i=0;i<(int)g.p.size();i++)if(U(g.root(i))==index)mg+=16*multiplicity[i/2];
 cout<<name<<" "<<comps<<" "<<iso<<" "<<big<<" "<<mg<<"\n"<<flush;
}
int main(int argc,char **argv){
 for(int i=1;i<argc;i++){
   ifstream in(argv[i],ios::binary);
   if(!in||filesystem::file_size(argv[i])%16)throw runtime_error("invalid input");
   U a[2];
   while(in.read((char*)a,16)){
     U y=a[1]&((1ULL<<56)-1);
     assert(a[0]<y);
     key.push_back(a[0]);key.push_back(y);multiplicity.push_back(a[1]>>56);
   }
   assert(in.eof()&&!in.bad());
 }
 int n=key.size();
 cout<<"classes "<<n<<" labeled "<<32*accumulate(multiplicity.begin(),multiplicity.end(),U(0))<<"\n"<<flush;
 assert(n==90406952);
 vector<Arc> arcs(n);
 for(int i=0;i<n;i++)arcs[i]={key[i],i};
 sort(arcs.begin(),arcs.end(),[](Arc a,Arc b){return a.key!=b.key?a.key<b.key:a.id<b.id;});
 vector<pair<int,int>> links[6];
 U lines=0,degree1=0,maxdeg=0;
 vector<int> bucket[1400];
 vector<int> cnt;
 for(int start=0,end;start<n;start=end){
   end=start+1;
   while(end<n&&arcs[end].key==arcs[start].key)end++;
   int d=end-start;
   lines++;degree1+=d==1;maxdeg=max(maxdeg,U(d));
   if(d==1)continue;
   DSU local(d);
   vector<pair<int,int>> pairs[6];
   cnt.assign(d,0);
   vector<int> touched;
   for(int i=0;i<d;i++){
     U c=key[arcs[start+i].id^1];
     for(int h=0;h<5;h++,c>>=11){
       auto &v=bucket[c&2047];
       if(v.empty())touched.push_back(c&2047);
       for(int j:v)cnt[j]++;
       v.push_back(i);
     }
     for(int j=0;j<i;j++)if(cnt[j]){
       assert(cnt[j]<=3);
       pairs[5-cnt[j]].emplace_back(i,j);cnt[j]=0;
     }
   }
   for(int t:touched)bucket[t].clear();
   auto add=[&](int a,int b,int k){
     if(local.join(a,b))links[k].emplace_back(arcs[start+a].id,arcs[start+b].id);
   };
   for(int k=2;k<=4;k++)for(auto [a,b]:pairs[k])add(a,b,k);
   for(int i=1;i<d;i++)add(0,i,5);
 }
 cout<<"active_partitions "<<lines<<" degree_one "<<degree1<<" max_degree "<<maxdeg<<"\n";
 vector<Arc>().swap(arcs);
 cout<<"moves components isolated largest_classes largest_labeled_by_class_size\n";
 DSU g(n);
 for(int k=2;k<=5;k++){
   for(auto [i,j]:links[k]){g.join(i,j);g.join(i^1,j^1);}
   stats(g,to_string(k));
 }
 for(int i=0;i<n;i++)if(g.p[i]==-1)
    cout<<"exception "<<key[i]<<" "<<key[i^1]<<"\n";
 for(int i=0;i<n;i+=2)g.join(i,i+1);
 stats(g,"5+transpose");
}
