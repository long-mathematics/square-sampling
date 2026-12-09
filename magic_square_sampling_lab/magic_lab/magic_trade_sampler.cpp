#include "magic_trade_graph.hpp"

#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <unordered_set>

using magic_trade::Square;

void print_square(const Square& a, int n) {
    std::cout << '[';
    for (int r = 0; r < n; ++r) {
        if (r) std::cout << ',';
        std::cout << '[';
        for (int c = 0; c < n; ++c) {
            if (c) std::cout << ',';
            std::cout << a[std::size_t(r) * n + c];
        }
        std::cout << ']';
    }
    std::cout << ']';
}

Square read_one(const std::string& path, int n) {
    std::ifstream file;
    std::istream* input = &std::cin;
    if (path != "-") {
        file.open(path);
        if (!file) throw std::runtime_error("Cannot open input: " + path);
        input = &file;
    }
    Square a(magic_trade::checked_cells(n));
    for (int& value : a)
        if (!(*input >> value)) throw std::runtime_error("Input has too few entries.");
    int extra;
    if (*input >> extra) throw std::runtime_error("Input has more than n*n entries.");
    if (!magic_trade::is_magic(a, n)) throw std::runtime_error("Input is not a normal magic square.");
    return a;
}

std::vector<Square> read_many(const std::string& path, int n) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open input: " + path);
    std::vector<Square> result;
    const auto cells = magic_trade::checked_cells(n);
    int first;
    while (input >> first) {
        Square a(cells);
        a[0] = first;
        for (std::size_t i = 1; i < cells; ++i)
            if (!(input >> a[i])) throw std::runtime_error("Incomplete square at end of input.");
        if (!magic_trade::is_magic(a, n)) throw std::runtime_error("Input contains a nonmagic square.");
        result.push_back(std::move(a));
    }
    return result;
}

std::uint64_t key4(const Square& a) {
    std::uint64_t result = 0;
    for (int i = 0; i < 16; ++i) result |= std::uint64_t(a[i] - 1) << (4 * i);
    return result;
}

void validate4(const std::string& squares_file, const std::string& edges_file) {
    auto squares = read_many(squares_file, 4);
    if (squares.size() != 7040) throw std::runtime_error("Expected all 7040 order-four squares.");
    std::unordered_map<std::uint64_t, std::uint32_t> index;
    for (std::uint32_t i = 0; i < squares.size(); ++i)
        if (!index.emplace(key4(squares[i]), i).second)
            throw std::runtime_error("Duplicate square in enumeration.");
    std::ifstream input(edges_file);
    if (!input) throw std::runtime_error("Cannot open edge file.");
    std::unordered_set<std::uint64_t> edges;
    std::vector<std::size_t> expected_degrees(squares.size(), 0);
    std::uint32_t a, b;
    while (input >> a >> b) {
        if (a >= b || b >= squares.size()) throw std::runtime_error("Invalid edge index.");
        if (!edges.insert((std::uint64_t(a) << 32) | b).second)
            throw std::runtime_error("Duplicate edge.");
        ++expected_degrees[a];
        ++expected_degrees[b];
    }
    if (edges.size() != 56384) throw std::runtime_error("Expected 56384 reference edges.");
    magic_trade::Graph graph(4, true);
    std::uint64_t generated_directed_edges = 0;
    for (std::uint32_t i = 0; i < squares.size(); ++i) {
        auto moves = graph.neighbors(squares[i]);
        if (moves.size() != expected_degrees[i])
            throw std::runtime_error("Degree mismatch at square " + std::to_string(i));
        std::unordered_set<std::uint32_t> neighbors;
        for (const auto& move : moves) {
            auto target = magic_trade::apply_move(squares[i], move);
            if (!magic_trade::is_magic(target, 4)
                || magic_trade::cayley_distance(squares[i], target) != move.distance
                || move.distance > 4)
                throw std::runtime_error("Invalid generated move.");
            auto found = index.find(key4(target));
            if (found == index.end()) throw std::runtime_error("Generated unknown square.");
            const auto j = found->second;
            if (!neighbors.insert(j).second) throw std::runtime_error("Duplicate generated neighbor.");
            const auto lo = std::min(i, j), hi = std::max(i, j);
            if (!edges.count((std::uint64_t(lo) << 32) | hi))
                throw std::runtime_error("Generated edge absent from complete reference graph.");
        }
        generated_directed_edges += moves.size();
    }
    std::cout << "{\"validated\":true,\"order\":4,\"vertices\":" << squares.size()
              << ",\"undirected_edges\":" << generated_directed_edges / 2
              << ",\"local_templates\":" << graph.local_template_count()
              << ",\"compiled_templates\":" << graph.compiled_move_count()
              << ",\"checks\":\"Every neighborhood exactly equals the independently computed pairwise graph; no duplicate neighbors; every target and exact distance verified.\"}\n";
}

void check_path(int n, const std::string& path) {
    const auto squares = read_many(path, n);
    if (squares.empty()) throw std::runtime_error("Empty path.");
    magic_trade::Graph graph(n, n <= 5);
    std::vector<int> distances;
    std::vector<std::size_t> degrees;
    for (std::size_t i = 0; i < squares.size(); ++i) {
        auto moves = graph.neighbors(squares[i]);
        degrees.push_back(moves.size());
        if (i + 1 == squares.size()) continue;
        bool found = false;
        for (const auto& move : moves) {
            if (magic_trade::apply_move(squares[i], move) == squares[i + 1]) {
                if (found) throw std::runtime_error("Duplicate path edge.");
                found = true;
                distances.push_back(move.distance);
            }
        }
        if (!found) throw std::runtime_error("Path edge absent from generated graph.");
    }
    std::cout << "{\"validated\":true,\"order\":" << n
              << ",\"states\":" << squares.size() << ",\"degrees\":[";
    for (std::size_t i = 0; i < degrees.size(); ++i) { if (i) std::cout << ','; std::cout << degrees[i]; }
    std::cout << "],\"distances\":[";
    for (std::size_t i = 0; i < distances.size(); ++i) { if (i) std::cout << ','; std::cout << distances[i]; }
    std::cout << "]}\n";
}

void usage() {
    std::cerr << "Usage:\n"
              << "  magic_trade_sampler degree n [square.txt|-]\n"
              << "  magic_trade_sampler neighbors n [square.txt|-]\n"
              << "  magic_trade_sampler chain n steps seed [square.txt|-]\n"
              << "  magic_trade_sampler validate4 magic4.txt magic4_cayley4_edges.tsv\n"
              << "  magic_trade_sampler checkpath n path.txt\n"
              << "Entries are whitespace-separated. The chain has uniform stationary\n"
              << "distribution, but is reducible at order seven and infinitely many orders.\n"
              << "Finite runs are not guaranteed to be globally uniform.\n";
}

int main(int argc, char** argv) {
    try {
        if (argc < 3) { usage(); return 2; }
        const std::string command = argv[1];
        if (command == "validate4") {
            if (argc != 4) { usage(); return 2; }
            validate4(argv[2], argv[3]);
            return 0;
        }
        const int n = std::stoi(argv[2]);
        if (command == "checkpath") {
            if (argc != 4) { usage(); return 2; }
            check_path(n, argv[3]);
            return 0;
        }
        if (command == "degree" || command == "neighbors") {
            if (argc > 4) { usage(); return 2; }
            const auto square = read_one(argc > 3 ? argv[3] : "-", n);
            magic_trade::Graph graph(n, n <= 5);
            const auto moves = command == "neighbors" ? graph.neighbors(square) : std::vector<magic_trade::Move>{};
            const auto degree = command == "neighbors" ? moves.size() : graph.degree(square);
            std::cout << "{\"order\":" << n << ",\"degree\":" << degree
                      << ",\"local_templates\":" << graph.local_template_count()
                      << ",\"compiled_templates\":" << graph.compiled_move_count();
            if (command == "neighbors") {
                std::cout << ",\"neighbors\":[";
                for (std::size_t j = 0; j < moves.size(); ++j) {
                    if (j) std::cout << ',';
                    const auto& move = moves[j];
                    std::cout << "{\"distance\":" << int(move.distance) << ",\"changed_positions\":[";
                    for (int i = 0; i < move.size; ++i) { if (i) std::cout << ','; std::cout << move.positions[i]; }
                    std::cout << "],\"square\":";
                    print_square(magic_trade::apply_move(square, move), n);
                    std::cout << '}';
                }
                std::cout << ']';
            }
            std::cout << "}\n";
            return 0;
        }
        if (command == "chain") {
            if (argc < 5 || argc > 6) { usage(); return 2; }
            const auto steps = std::stoull(argv[3]);
            const auto seed = std::stoull(argv[4]);
            auto initial = read_one(argc > 5 ? argv[5] : "-", n);
            magic_trade::Graph graph(n, n <= 5);
            std::mt19937_64 random(seed);
            auto result = magic_trade::run_chain(graph, std::move(initial), steps, random);
            if (!magic_trade::is_magic(result.square, n)) throw std::runtime_error("Invalid final chain state.");
            std::cout << "{\"order\":" << n << ",\"steps\":" << result.steps
                      << ",\"seed\":" << seed << ",\"nonself_proposals\":" << result.proposals
                      << ",\"accepted\":" << result.accepted << ",\"final_degree\":" << result.final_degree
                      << ",\"guarantee\":\"Uniform stationary distribution; the chain is reducible at order seven and infinitely many orders, so it is not a general uniform sampler.\",\"square\":";
            print_square(result.square, n);
            std::cout << "}\n";
            return 0;
        }
        usage();
        return 2;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}
