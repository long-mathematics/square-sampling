#include <array>
#include <fstream>
#include <iostream>
#include <vector>

// Exhaustive enumeration.  Once the first two rows a..h and entry j
// are fixed, the two diagonals and row/column sums force the rest.
struct Row { std::array<int,4> a; unsigned mask; };
int main(int argc, char** argv) {
  std::vector<Row> rows;
  for(int a=1;a<=16;++a) for(int b=1;b<=16;++b)
  for(int c=1;c<=16;++c) {
    int d=34-a-b-c;
    if(d<1 || d>16 || a==b || a==c || a==d || b==c || b==d || c==d) continue;
    rows.push_back({{a,b,c,d}, (1u<<(a-1))|(1u<<(b-1))|(1u<<(c-1))|(1u<<(d-1))});
  }
  std::ofstream out(argc>1 ? argv[1] : "magic4.txt");
  long count=0;
  for(const auto& x:rows) for(const auto& y:rows) {
    if(x.mask & y.mask) continue;
    int a=x.a[0],b=x.a[1],c=x.a[2],d=x.a[3];
    int e=y.a[0],f=y.a[1],g=y.a[2],h=y.a[3];
    int twice_t=34-g+e-f+h;
    if(twice_t&1) continue;
    for(int j=1;j<=16;++j) {
      int k=twice_t/2-j;
      int i=d+g+j-a-e, l=a+f+k-d-h;
      std::array<int,16> z{a,b,c,d,e,f,g,h,i,j,k,l,34-a-e-i,34-b-f-j,34-c-g-k,34-d-h-l};
      unsigned mask=0;
      bool good=true;
      for(int v:z) {
        if(v<1 || v>16 || (mask&(1u<<(v-1)))) { good=false; break; }
        mask |= 1u<<(v-1);
      }
      if(!good) continue;
      for(int t=0;t<16;++t) out << z[t] << (t==15?'\n':' ');
      ++count;
    }
  }
  std::cout << "sum-34 ordered rows=" << rows.size() << " normal magic squares=" << count << "\n";
}
