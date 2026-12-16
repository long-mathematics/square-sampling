// Independent graph check at k=5. Union the two endpoint roles of each
// supported incidence, without building any edges between classes.
#include <bits/stdc++.h>
using namespace std;
using U = uint64_t;
unordered_map<U,int> index_of;
vector<int> parent, sizes;
int id(U key){
    auto [i,inserted] = index_of.emplace(key,parent.size());
    if(inserted){
        parent.push_back(i->second);
        sizes.push_back(1);
        parent.push_back(i->second+1);
        sizes.push_back(1);
    }
    return i->second;
}
int find_root(int i){
    while(i!=parent[i]){
        parent[i]=parent[parent[i]];
        i=parent[i];
    }
    return i;
}
void link_roles(int i,int j){
    i=find_root(i);
    j=find_root(j);
    if(i==j)return;
    if(sizes[i]<sizes[j])swap(i,j);
    parent[j]=i;
    sizes[i]+=sizes[j];
}
int main(int argc,char **argv){
    index_of.reserve(3300000);
    U classes=0;
    for(int i=1;i<argc;i++){
        ifstream in(argv[i],ios::binary);
        if(!in||filesystem::file_size(argv[i])%16)throw runtime_error("invalid input");
        U a[2];
        while(in.read((char*)a,16)){
            int r=id(a[0]),c=id(a[1]&((U(1)<<56)-1));
            link_roles(r,c+1);
            link_roles(r+1,c);
            classes+=2;
        }
        assert(in.eof()&&!in.bad());
    }
    int components=0, pairs=0;
    for(int i=0;i<(int)parent.size();i++)if(i==parent[i]){
        components++;
        pairs+=sizes[i]==2;
    }
    cout<<"classes "<<classes<<" roles "<<parent.size()<<" components "<<components<<" two_role_components "<<pairs<<"\n";
    assert(classes==90406952 && parent.size()==6407302 && components==13 && pairs==12);
}
