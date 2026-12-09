// Independent abstract distance-four template enumeration.
// No shared header, catalogue, compiled constraints, or graph data are used.
#include <algorithm>
#include <array>
#include <iostream>
#include <iterator>
#include <numeric>
#include <set>
#include <vector>

struct Permutation { std::vector<int> image; int distance; };

bool next_subset(std::vector<int>& a, int universe) {
    int j=static_cast<int>(a.size())-1;
    while(j>=0 && a[j]==universe-static_cast<int>(a.size())+j) --j;
    if(j<0) return false;
    ++a[j];
    for(int i=j+1;i<static_cast<int>(a.size());++i) a[i]=a[i-1]+1;
    return true;
}

int transposition_distance(const std::vector<int>& image) {
    std::vector<bool> seen(image.size(),false);
    int cycles=0;
    for(int i=0;i<static_cast<int>(image.size());++i) if(!seen[i]) {
        ++cycles;
        int t=i;
        do { seen[t]=true; t=image[t]; } while(t!=i);
    }
    return static_cast<int>(image.size())-cycles;
}

int main() {
    std::array<std::vector<Permutation>,9> permutations;
    for(int k=4;k<=8;++k) {
        std::vector<int> p(k);
        std::iota(p.begin(),p.end(),0);
        do {
            bool fixed=false;
            for(int i=0;i<k;++i) if(p[i]==i) fixed=true;
            if(fixed) continue;
            int d=transposition_distance(p);
            if(d<=4) permutations[k].push_back({p,d});
        } while(std::next_permutation(p.begin(),p.end()));
    }
    unsigned long long before_pruning=0,after_pruning=0;
    for(int rows=2;rows<=4;++rows)
    for(int columns=2;columns<=4;++columns)
    for(int k=4;k<=8;++k) {
        if(k>rows*columns) continue;
        std::vector<int> support(k);
        std::iota(support.begin(),support.end(),0);
        do {
            std::vector<int> row_count(rows,0),column_count(columns,0);
            for(int cell:support) { ++row_count[cell/columns]; ++column_count[cell%columns]; }
            if(std::any_of(row_count.begin(),row_count.end(),[](int x){return x<2;})
               ||std::any_of(column_count.begin(),column_count.end(),[](int x){return x<2;})) continue;
            for(const auto& permutation:permutations[k]) {
                ++before_pruning;
                bool prune=false;
                for(int line=0;line<rows+columns;++line) {
                    std::set<int> old_labels,new_labels;
                    for(int i=0;i<k;++i) {
                        bool on_line=line<rows ? support[i]/columns==line
                                             : support[i]%columns==line-rows;
                        if(on_line) { old_labels.insert(i); new_labels.insert(permutation.image[i]); }
                    }
                    std::vector<int> removed,added;
                    std::set_difference(old_labels.begin(),old_labels.end(),new_labels.begin(),new_labels.end(),std::back_inserter(removed));
                    std::set_difference(new_labels.begin(),new_labels.end(),old_labels.begin(),old_labels.end(),std::back_inserter(added));
                    if(removed.size()==1 && added.size()==1) { prune=true; break; }
                }
                if(prune) continue;
                ++after_pruning;
                std::cout<<rows<<' '<<columns<<' '<<k<<' '<<permutation.distance;
                for(int cell:support) std::cout<<' '<<cell;
                for(int image:permutation.image) std::cout<<' '<<image;
                std::cout<<'\n';
            }
        } while(next_subset(support,rows*columns));
    }
    std::cerr<<"Unpruned abstract templates: "<<before_pruning
             <<"; after one-on-one line pruning: "<<after_pruning<<'\n';
}
