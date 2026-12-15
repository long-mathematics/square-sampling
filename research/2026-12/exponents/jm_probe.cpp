// Diagnostic only. g++ -O3 -std=c++17 jm_probe.cpp -o jm_probe && ./jm_probe
#include <array>
#include <vector>
#include <iostream>
#include <random>
#include <cassert>
#include <cmath>
using namespace std;
struct Line {
    int v[2],m=0;
    void push(int a){ assert(m<2);v[m++]=a; }
    void erase(int a){ int j=v[0]==a?0:1;assert(j<m && v[j]==a);v[j]=v[--m]; }
};
struct Walk {
    int n,N,neg=-1;
    mt19937_64 gen;
    vector<Line> xy,xz,yz;
    vector<signed char> f;
    Walk(int n,int seed):n(n),N(n*n),gen(seed),xy(N),xz(N),yz(N),f(n*N){
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)set(i,j,(i+j)%n,1);
    }
    void set(int i,int j,int k,int d){
        int a=i*N+j*n+k;
        if(f[a]==1){xy[i*n+j].erase(k);xz[i*n+k].erase(j);yz[j*n+k].erase(i);}
        f[a]+=d; assert(abs(f[a])<=1);
        if(f[a]==1){xy[i*n+j].push(k);xz[i*n+k].push(j);yz[j*n+k].push(i);}
        if(f[a]==-1)neg=a;
    }
    int rnd(int b){return uniform_int_distribution<int>(0,b-1)(gen);}
    void step(){
        if(gen()&1)return;
        int a=neg,m=2;
        if(a<0){m=1;do a=rnd(n*N);while(f[a]!=0);}
        int i=a/N,j=a/n%n,k=a%n;
        int x=yz[j*n+k].v[rnd(m)],y=xz[i*n+k].v[rnd(m)],z=xy[i*n+j].v[rnd(m)];
        neg=-1;
        set(x,j,k,-1);set(i,y,k,-1);set(i,j,z,-1);set(x,y,z,-1);
        set(i,j,k,1);set(i,y,z,1);set(x,j,z,1);set(x,y,k,1);
    }
    vector<int> snapshot(){
        vector<int> a;
        for(int i=0;i<N;i++) for(int j=0;j<xy[i].m;j++) a.push_back(i*n+xy[i].v[j]);
        assert(int(a.size())==N+(neg>=0));a.push_back(neg);return a;
    }
    double correlation(const vector<int>& a){
        int u=-n;
        for(int j=0;j<int(a.size())-1;j++)u+=f[a[j]];
        if(a.back()>=0)u-=f[a.back()];
        return double(u)/(N-n+2*(a.back()>=0));
    }
};
int main(){
    cout<<"n blocks n_times_proper lag_0.5 lag_1 lag_2 lag_4\n";
    for(int n:{8,12,16,24,32,48,64,96,128}){
        Walk w(n,261202237+n);
        int b=max(400,16000000/(4*n*n));long long proper=0;
        for(int t=0;t<50*n*n;t++)w.step();
        double r[4]={};
        for(int i=0;i<b;i++){
            auto a=w.snapshot();
            for(int j=0,t=0;j<4;j++){
                for(;t<(n*n/2<<j);t++){w.step();proper+=w.neg<0;}
                r[j]+=w.correlation(a);
            }
        }
        cout<<n<<" "<<b<<" "<<proper/(4.*n*b);
        for(auto x:r)cout<<" "<<x/b;
        cout<<endl;
    }
}
