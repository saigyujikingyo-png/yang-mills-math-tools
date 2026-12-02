// Replay the ordinary roots. Interior restarts depend only on the frozen exterior.
// The archived driver is itself a complete translation unit with a recorded hash.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
namespace archived {
#include "radial_shell_pointset_probe.cpp"
}

int main(int argc, char** argv) {
    using namespace archived;
    using namespace pointset;
    if (argc != 2) throw std::invalid_argument("expected chain number");
    int chain = std::stoi(argv[1]);
    if (chain < 0 || chain >= 12) throw std::invalid_argument("invalid chain number");
    Grid grid(side);
    Lattice lattice(side, side, true);
    Source origin(grid);
    Shell unit(grid, 1);
    if (unit.crossings(grid) || unit.interior.size() != 32)
        throw std::logic_error("unit core geometry changed");
    for (int e : origin.edges)
        if (unit.region[e] != 0) throw std::logic_error("source leaves unit core");
    std::vector<Source> centers;
    std::array<std::array<std::vector<int>,2>,16> balls;
    for (int mask = 0; mask < 16; ++mask) {
        Source source = origin;
        for (auto& edge : source.edges) {
            auto site = grid.coords(edge/4);
            for (int j=0; j<4; ++j) site[j] += ((mask>>j)&1)*(side/2);
            edge = 4*grid.index(site) + edge%4;
        }
        centers.push_back(source);
        if (mask%5 == 0) {
            for (int r=2; r<=3; ++r) {
                Shell cut(grid,r);
                if (cut.crossings(grid)) throw std::logic_error("shell crossing");
                for (int edge : cut.interior) {
                    auto site = grid.coords(edge/4);
                    for (int j=0; j<4; ++j) site[j] += ((mask>>j)&1)*(side/2);
                    balls[mask][r-2].push_back(4*grid.index(site)+edge%4);
                }
            }
        }
    }
    Random bulk(root_seed(chain));
    Field field = lattice.initialize(bulk,chain%2);
    for (int i=0; i<(chain%4<2 ? 512 : 768); ++i) lattice.sweep(field,beta,bulk);
    std::cout << "root,center,field,A0,A1,A2,A3,B0,B1,B2,B3";
    for (int r=2; r<=3; ++r) for (int b=0; b<8; ++b) std::cout << ",r" << r << "b" << b;
    std::cout << '\n' << std::setprecision(16);
    for (int root=0; root<roots; ++root) {
        for (int i=0; i<4; ++i) lattice.sweep(field,beta,bulk);
        Field clone = field;
        for (int center=0; center<16; ++center) {
            const auto& source = centers[center];
            std::cout << root << ',' << center << ',' << source(field)[0];
            for (int branch=0; branch<8; ++branch) {
                Random rng(78047902310131ULL + (((chain*roots+root)*16+center)*8+branch)*1000000007ULL);
                for (int e : source.edges) clone[e] = branch<4 ? field[e] : rng.haar();
                double sum = 0;
                for (int sweep=1; sweep<=16; ++sweep) {
                    for (int e : source.edges) lattice.update_edge(clone,e,beta,rng);
                    if (sweep>=9) sum += source(clone)[0];
                }
                std::cout << ',' << sum/8;
            }
            for (int e : source.edges) clone[e] = field[e];
            for (int r=2; r<=3; ++r) {
                const auto& edges = balls[center][r-2];
                for (int b=0; b<8; ++b) {
                    if (edges.empty()) { std::cout << ",nan"; continue; }
                    for (int e : edges) clone[e] = field[e];
                    auto tag = ((((chain*roots+root)*16+center)*2+r-2)*8+b);
                    Random rng(90301731721797ULL + tag*1000000007ULL);
                    for (int k=0; k<12; ++k)
                        for (int e : edges) lattice.update_edge(clone,e,beta,rng);
                    std::cout << ',' << source(clone)[0];
                }
                for (int e : edges) clone[e] = field[e];
            }
            std::cout << '\n';
        }
    }
    if (!std::cout) throw std::runtime_error("incomplete output");
    return 0;
}
