#include "magic_trade_graph.hpp"
#include <fstream>
#include <iostream>
#include <set>
#include <string>

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("Supply order-four and order-five seed files.");
        std::cout << "{\"validated\":true,\"streaming_matches_cached\":[";
        for (int n = 4; n <= 5; ++n) {
            std::ifstream input(argv[n-3]);
            magic_trade::Square a(n*n);
            for (int& x : a) if (!(input >> x)) throw std::runtime_error("Incomplete seed.");
            if (!magic_trade::is_magic(a,n)) throw std::runtime_error("Seed is not magic.");
            magic_trade::Graph streaming(n,false), cached(n,true);
            auto sm=streaming.neighbors(a), cm=cached.neighbors(a);
            std::set<magic_trade::Square> ss,cs;
            for(const auto&m:sm)ss.insert(magic_trade::apply_move(a,m));
            for(const auto&m:cm)cs.insert(magic_trade::apply_move(a,m));
            if(ss!=cs || ss.size()!=sm.size() || cs.size()!=cm.size())
                throw std::runtime_error("Streaming/cached mismatch or duplicate.");
            if(n==5 && ss.size()!=10)throw std::runtime_error("Incorrect Siamese order-five degree.");
            if(n>4)std::cout<<',';
            std::cout<<"{\"order\":"<<n<<",\"degree\":"<<sm.size()<<'}';
        }
        std::cout<<"]}\n";
        return 0;
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
