// Brute-force a few column sets, independently of the convolution.
// Count pairs using the actual 720 transversals of each of 720^2 arrays.
#include "kits.hpp"
using Line = array<int,6>;
U check(int id) {
    auto [i,j,k]=kits.at(id);
    vector<vector<int>> earlier(720);
    for(int a=0;a<720;a++)for(int b=0;b<a;b++){
        int t[6];bool ok=true;
        for(int r=0;r<6;r++)t[perms[a][r]]=perms[b][r];
        for(int r=0;r<6;r++)if(t[r]==r||t[t[r]]!=r)ok=false;
        if(ok)earlier[a].push_back(b);
    }
    U total=0;
    for(auto &x:perms)for(auto &y:perms){
        int t[6][6];
        for(int r=0;r<6;r++){
            t[r][0]=blocks[i][r];t[r][2]=blocks[j][x[r]];t[r][4]=blocks[k][y[r]];
            for(int a:{0,2,4})t[r][a+1]=37-t[r][a];
        }
        bool valid[720];
        for(int a=0;a<720;a++){
            auto &p=perms[a];
            int s=0;for(int r=0;r<6;r++)s+=t[r][p[r]];
            if((valid[a]=s==111))for(int b:earlier[a])total+=valid[b];
        }
    }
    return total;
}
int main(){
    generate();
    for(int id:{0,1,2,142912,285823})cout<<id<<" "<<check(id)<<endl;
}
