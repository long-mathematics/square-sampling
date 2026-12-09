#include "magic_trade_graph.hpp"
#include <iostream>

// One line: row count, column count, support size, Cayley distance,
// then local support cells and the relative permutation.
int main() {
    for (const auto& t : magic_trade::detail::catalog()) {
        std::cout << int(t.rows) << ' ' << int(t.columns) << ' '
                  << int(t.size) << ' ' << int(t.distance);
        for (int i = 0; i < t.size; ++i) std::cout << ' ' << int(t.cells[i]);
        for (int i = 0; i < t.size; ++i) std::cout << ' ' << int(t.permutation[i]);
        std::cout << '\n';
    }
}
