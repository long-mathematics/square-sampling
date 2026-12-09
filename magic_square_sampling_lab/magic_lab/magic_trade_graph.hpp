#ifndef MAGIC_TRADE_GRAPH_HPP
#define MAGIC_TRADE_GRAPH_HPP

// Exact enumeration of normal-magic neighbours within four arbitrary entry
// transpositions.  A neighbour is stored as a constant-size move, not as a
// copied n*n array.  For variable n the streaming enumeration takes O(n^8)
// arithmetic operations. The graph is reducible at order seven and
// infinitely many orders; this kernel is not a general uniform sampler.

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

namespace magic_trade {

using Square = std::vector<int>;

struct Move {
    std::array<std::uint32_t, 8> positions{};
    std::array<std::uint8_t, 8> permutation{};
    std::uint8_t size = 0;
    std::uint8_t distance = 0;
};

struct Constraint {
    std::uint8_t plus = 0;
    std::uint8_t minus = 0;
};

inline int bit_count(unsigned x) {
    int count = 0;
    while (x) { x &= x - 1; ++count; }
    return count;
}

inline int least_bit(unsigned x) {
    int result = 0;
    while ((x & 1u) == 0) { x >>= 1; ++result; }
    return result;
}

inline std::size_t checked_cells(int n) {
    if (n < 1 || std::int64_t(n) * n > std::numeric_limits<int>::max())
        throw std::invalid_argument("Order must be positive and n*n fit in int.");
    return std::size_t(n) * n;
}

inline bool is_magic(const Square& a, int n) {
    const std::size_t cells = checked_cells(n);
    if (a.size() != cells) return false;
    const std::int64_t target = std::int64_t(n) * (std::int64_t(cells) + 1) / 2;
    std::vector<bool> seen(cells + 1, false);
    std::vector<std::int64_t> rows(n, 0), columns(n, 0);
    std::int64_t main = 0, anti = 0;
    for (int r = 0; r < n; ++r) for (int c = 0; c < n; ++c) {
        const int value = a[std::size_t(r) * n + c];
        if (value < 1 || std::size_t(value) > cells || seen[value]) return false;
        seen[value] = true;
        rows[r] += value;
        columns[c] += value;
        if (r == c) main += value;
        if (r + c == n - 1) anti += value;
    }
    return main == target && anti == target
        && std::all_of(rows.begin(), rows.end(), [=](auto x) { return x == target; })
        && std::all_of(columns.begin(), columns.end(), [=](auto x) { return x == target; });
}

inline Square apply_move(const Square& a, const Move& move) {
    Square result = a; // One O(n^2) copy when a move is actually selected.
    for (int i = 0; i < move.size; ++i)
        result[move.positions[i]] = a[move.positions[move.permutation[i]]];
    return result;
}

inline int cayley_distance(const Square& a, const Square& b) {
    if (a.size() != b.size()) throw std::invalid_argument("Different array sizes.");
    const int cells = static_cast<int>(a.size());
    std::vector<int> permutation(cells);
    std::vector<bool> seen(cells, false);
    for (int i = 0; i < cells; ++i) permutation[a[i] - 1] = b[i] - 1;
    int cycles = 0;
    for (int i = 0; i < cells; ++i) if (!seen[i]) {
        ++cycles;
        int t = i;
        do { seen[t] = true; t = permutation[t]; } while (t != i);
    }
    return cells - cycles;
}

namespace detail {

struct LocalTemplate {
    std::array<std::uint8_t, 8> cells{};
    std::array<std::uint8_t, 8> permutation{};
    std::array<Constraint, 10> constraints{};
    std::uint8_t rows = 0, columns = 0, size = 0, distance = 0, count = 0;
};

struct CompiledMove {
    Move move;
    std::array<Constraint, 10> constraints{};
    std::uint8_t count = 0;
};

inline bool add_constraint(unsigned old_mask,
                           const std::array<std::uint8_t, 8>& permutation,
                           int size, std::vector<Constraint>& constraints) {
    unsigned new_mask = 0;
    for (int i = 0; i < size; ++i)
        if (old_mask & (1u << i)) new_mask |= 1u << permutation[i];
    unsigned plus = new_mask & ~old_mask;
    unsigned minus = old_mask & ~new_mask;
    // A one-for-one exchange in a line would force two distinct entries
    // to be equal, so it cannot occur in a normal magic square.
    if (bit_count(plus) == 1) return false;
    if (plus) {
        if (plus > minus) std::swap(plus, minus);
        constraints.push_back({std::uint8_t(plus), std::uint8_t(minus)});
    }
    return true;
}

inline void canonicalize(std::vector<Constraint>& constraints) {
    std::sort(constraints.begin(), constraints.end(), [](auto a, auto b) {
        const int ac = bit_count(a.plus), bc = bit_count(b.plus);
        if (ac != bc) return ac < bc;
        if (a.plus != b.plus) return a.plus < b.plus;
        return a.minus < b.minus;
    });
    constraints.erase(std::unique(constraints.begin(), constraints.end(),
        [](auto a, auto b) { return a.plus == b.plus && a.minus == b.minus; }),
        constraints.end());
}

inline bool next_combination(std::vector<int>& values, int total) {
    const int count = static_cast<int>(values.size());
    int j = count - 1;
    while (j >= 0 && values[j] == total - count + j) --j;
    if (j < 0) return false;
    ++values[j];
    for (int i = j + 1; i < count; ++i) values[i] = values[i - 1] + 1;
    return true;
}

inline std::vector<LocalTemplate> make_catalog() {
    struct Permutation { std::array<std::uint8_t, 8> p{}; int distance = 0; };
    std::array<std::vector<Permutation>, 9> permutations;
    for (int k = 4; k <= 8; ++k) {
        std::vector<int> p(k);
        std::iota(p.begin(), p.end(), 0);
        do {
            bool fixed_point = false;
            for (int i = 0; i < k; ++i) if (p[i] == i) fixed_point = true;
            if (fixed_point) continue;
            unsigned seen = 0;
            int cycles = 0;
            for (int i = 0; i < k; ++i) if (!(seen & (1u << i))) {
                ++cycles;
                int t = i;
                do { seen |= 1u << t; t = p[t]; } while (t != i);
            }
            if (k - cycles > 4) continue;
            Permutation item;
            item.distance = k - cycles;
            for (int i = 0; i < k; ++i) item.p[i] = p[i];
            permutations[k].push_back(item);
        } while (std::next_permutation(p.begin(), p.end()));
    }
    std::vector<LocalTemplate> catalog;
    for (int rows = 2; rows <= 4; ++rows)
    for (int columns = 2; columns <= 4; ++columns)
    for (int k = std::max({4, 2 * rows, 2 * columns});
         k <= std::min(8, rows * columns); ++k) {
        std::vector<int> support(k);
        std::iota(support.begin(), support.end(), 0);
        do {
            std::array<int, 4> row_count{}, column_count{};
            for (int cell : support) {
                ++row_count[cell / columns];
                ++column_count[cell % columns];
            }
            bool admissible = true;
            for (int r = 0; r < rows; ++r) if (row_count[r] < 2) admissible = false;
            for (int c = 0; c < columns; ++c) if (column_count[c] < 2) admissible = false;
            if (!admissible) continue;
            for (const auto& p : permutations[k]) {
                std::vector<Constraint> constraints;
                bool possible = true;
                for (int line = 0; line < rows + columns; ++line) {
                    unsigned old_mask = 0;
                    for (int i = 0; i < k; ++i) {
                        const bool in_line = line < rows
                            ? support[i] / columns == line
                            : support[i] % columns == line - rows;
                        if (in_line) old_mask |= 1u << i;
                    }
                    if (!add_constraint(old_mask, p.p, k, constraints)) {
                        possible = false;
                        break;
                    }
                }
                if (!possible) continue;
                canonicalize(constraints);
                LocalTemplate item;
                item.rows = rows;
                item.columns = columns;
                item.size = k;
                item.distance = p.distance;
                item.permutation = p.p;
                item.count = constraints.size();
                for (int i = 0; i < k; ++i) item.cells[i] = support[i];
                std::copy(constraints.begin(), constraints.end(), item.constraints.begin());
                catalog.push_back(item);
            }
        } while (next_combination(support, rows * columns));
    }
    return catalog;
}

inline const std::vector<LocalTemplate>& catalog() {
    static const auto value = make_catalog();
    return value;
}

inline bool next_index_set(std::array<int, 4>& values, int count, int total) {
    int j = count - 1;
    while (j >= 0 && values[j] == total - count + j) --j;
    if (j < 0) return false;
    ++values[j];
    for (int i = j + 1; i < count; ++i) values[i] = values[i - 1] + 1;
    return true;
}

inline bool satisfied(const Square& a, const CompiledMove& move) {
    for (int j = 0; j < move.count; ++j) {
        std::int64_t sum = 0;
        unsigned plus = move.constraints[j].plus;
        unsigned minus = move.constraints[j].minus;
        while (plus) {
            const int i = least_bit(plus);
            plus &= plus - 1;
            sum += a[move.move.positions[i]];
        }
        while (minus) {
            const int i = least_bit(minus);
            minus &= minus - 1;
            sum -= a[move.move.positions[i]];
        }
        if (sum != 0) return false;
    }
    return true;
}

} // namespace detail

class Graph {
public:
    explicit Graph(int order, bool cache_compiled_moves = false)
        : n_(order), cells_(checked_cells(order)), cached_(cache_compiled_moves) {
        if (cached_)
            for_each_compiled([&](const detail::CompiledMove& m) {
                compiled_.push_back(m);
                return true;
            });
    }

    int order() const { return n_; }
    std::size_t compiled_move_count() const { return compiled_.size(); }
    static std::size_t local_template_count() { return detail::catalog().size(); }

    // The caller must provide a normal magic square.  Each valid move is
    // emitted once. Return false from the callback to stop early.
    template<class Callback>
    void visit_moves(const Square& a, Callback callback) const {
        if (a.size() != cells_) throw std::invalid_argument("Incorrect array size.");
        auto visit = [&](const detail::CompiledMove& m) {
            return !detail::satisfied(a, m) || callback(m.move);
        };
        if (cached_) {
            for (const auto& m : compiled_) if (!visit(m)) break;
        } else {
            for_each_compiled(visit);
        }
    }

    std::size_t degree(const Square& a) const {
        std::size_t result = 0;
        visit_moves(a, [&](const Move&) { ++result; return true; });
        return result;
    }

    std::vector<Move> neighbors(const Square& a) const {
        std::vector<Move> result;
        visit_moves(a, [&](const Move& move) { result.push_back(move); return true; });
        return result;
    }

    Move select_neighbor(const Square& a, std::size_t index) const {
        Move result;
        bool found = false;
        visit_moves(a, [&](const Move& move) {
            if (index == 0) { result = move; found = true; return false; }
            --index;
            return true;
        });
        if (!found) throw std::out_of_range("Neighbor index exceeds degree.");
        return result;
    }

private:
    template<class Callback>
    void for_each_compiled(Callback callback) const {
        for (const auto& local : detail::catalog()) {
            if (local.rows > n_ || local.columns > n_) continue;
            std::array<int, 4> rows{0, 1, 2, 3};
            do {
                std::array<int, 4> columns{0, 1, 2, 3};
                do {
            detail::CompiledMove m;
            m.move.size = local.size;
            m.move.distance = local.distance;
            m.move.permutation = local.permutation;
            std::vector<Constraint> constraints(local.constraints.begin(),
                                                local.constraints.begin() + local.count);
            unsigned main_mask = 0, anti_mask = 0;
            for (int i = 0; i < local.size; ++i) {
                const int r = rows[local.cells[i] / local.columns];
                const int c = columns[local.cells[i] % local.columns];
                m.move.positions[i] = std::uint32_t(std::size_t(r) * n_ + c);
                if (r == c) main_mask |= 1u << i;
                if (r + c == n_ - 1) anti_mask |= 1u << i;
            }
            if (!detail::add_constraint(main_mask, local.permutation, local.size, constraints)
                || !detail::add_constraint(anti_mask, local.permutation, local.size, constraints))
                continue;
            detail::canonicalize(constraints);
            m.count = constraints.size();
            std::copy(constraints.begin(), constraints.end(), m.constraints.begin());
            if (!callback(m)) return;
                } while (detail::next_index_set(columns, local.columns, n_));
            } while (detail::next_index_set(rows, local.rows, n_));
        }
    }

    int n_;
    std::size_t cells_;
    bool cached_;
    std::vector<detail::CompiledMove> compiled_;
};

// Convenience function: constant-size move descriptions, streaming topology.
inline std::vector<Move> neighbors(const Square& a, int n) {
    if (!is_magic(a, n)) throw std::invalid_argument("Input is not normal magic.");
    return Graph(n).neighbors(a);
}

struct ChainResult {
    Square square;
    std::uint64_t steps = 0, proposals = 0, accepted = 0;
    std::size_t final_degree = 0;
};

// Lazy MH with proposal uniform on {x} union N(x).  The off-diagonal
// probability is 1 / (2 max(deg(x)+1, deg(z)+1)).  Thus it is symmetric
// and has uniform stationary distribution, without any mixing claim.
template<class RandomEngine>
ChainResult run_chain(const Graph& graph, Square initial,
                      std::uint64_t steps, RandomEngine& random) {
    if (!is_magic(initial, graph.order()))
        throw std::invalid_argument("Initial state is not normal magic.");
    ChainResult result;
    result.square = std::move(initial);
    result.steps = steps;
    std::size_t current_degree = graph.degree(result.square);
    std::uniform_int_distribution<int> coin(0, 1);
    for (std::uint64_t step = 0; step < steps; ++step) {
        if (coin(random) == 0) continue;
        std::uniform_int_distribution<std::size_t> choose(0, current_degree);
        const std::size_t index = choose(random);
        if (index == current_degree) continue; // Proposal is the current state.
        ++result.proposals;
        const Move move = graph.select_neighbor(result.square, index);
        Square proposed = apply_move(result.square, move);
        const std::size_t proposed_degree = graph.degree(proposed);
        bool accept = current_degree >= proposed_degree;
        if (!accept) {
            // An exact rational Bernoulli; no floating-point probability.
            std::uniform_int_distribution<std::size_t> draw(1, proposed_degree + 1);
            accept = draw(random) <= current_degree + 1;
        }
        if (accept) {
            result.square = std::move(proposed);
            current_degree = proposed_degree;
            ++result.accepted;
        }
    }
    result.final_degree = current_degree;
    return result;
}

} // namespace magic_trade

#endif
