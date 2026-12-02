// Four disjoint Wilson bridges on the positive circle projected onto C3 invariants.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace frozen {
#include "paired_survival_orbit.cpp"
}

namespace cyclic {
using namespace frozen;
using namespace frozen::orbit;

Fields shifted(const Fields& segment, int side, int shift) {
    Fields result(segment.size());
    const int volume = side * side * side;
    for (size_t i = 0; i < segment.size(); ++i) {
        int site = int(i / 8) % volume;
        int dx = slice::mod(site % side + shift * (side / 3), side) - site % side;
        result[i] = segment[static_cast<size_t>(static_cast<long>(i) + 8L * dx)];
    }
    return result;
}

double proposal(Arm& arm, const Fields& raw, int sign, int stages, Random& rng) {
    auto from = arm.pin(raw, 0, 0);
    // The original label encoder translates by one for label 1 and by two for 3.
    auto to = arm.pin(raw, 0, sign == 1 ? 1 : 3);
    Fields conditioned = raw;
    arm.rotate_temporals(conditioned, from);
    arm.install_pin(conditioned, from.links);
    return arm.switch_log(conditioned, from.links, to.links, stages, rng);
}

double verify() {
    double error = 0;
    Random rng(8706142);
    for (int side : {3, 6}) {
        const int k = 2 * side / 3, n = 4 * k;
        Arm arm(side, k, 2.4);
        error = std::max(error, arm.check(rng, side, k));
        for (int seam : {0, 1}) {
            slice::Box box(side, n, side / 3, seam);
            const auto source = box.initial(rng, true);
            for (int parity : {-1, 1}) {
                const auto root = parity > 0 ? source : source_axes(source, side, n, {-1,1,false});
                for (int origin = 0; origin < n; ++origin) {
                    double total = 0;
                    for (int i = 0; i < 4; ++i) {
                        const auto part = arm.extract(root, n, origin + k*i, 1, parity*seam);
                        const auto moved = shifted(part, side, i % 3);
                        if (part != shifted(moved, side, -(i % 3)))
                            throw std::logic_error("spatial translation did not invert");
                        total += arm.action(moved) + arm.magnetic_boundary(moved, 0);
                    }
                    error = std::max(error, std::abs(total-box.action(source)));
                }
            }
        }
    }
    return error;
}

void run(int side, int seam, int chain) {
    if ((side != 3 && side != 6) || seam < 0 || seam > 1 || chain < 0 || chain >= 12)
        throw std::invalid_argument("side, seam or chain outside design");
    const int k = 2*side/3, n = 4*k, stages = side == 3 ? 128 : 512;
    const int records = side == 3 ? 40 : 20, warm = (side == 3 ? 384 : 512)*(1+(chain>=6));
    const double beta = side == 3 ? 2.299188 : 2.510363;
    const std::uint64_t seed = 6075289094623ULL+2524589ULL*side+329267ULL*chain+52957001ULL*seam;
    Random outer(seed), labels(seed+5283719), inner(seed+20495051);
    slice::Box box(side, n, side/3, seam);
    Arm arm(side, k, beta);
    auto source = box.initial(outer, chain % 2);
    for (int j=0; j<warm; ++j) box.sweep(source, beta, outer);
    std::cout << std::setprecision(17) << "# side " << side << " period " << n << " width " << k
              << " beta " << beta << " seam " << seam << " chain " << chain << " seed " << seed
              << " warm " << warm << " records " << records << " stages " << stages << '\n'
              << "root,origin,twist,plaquette,shift0,dir0,w0,shift1,dir1,w1,"
              << "shift2,dir2,w2,shift3,dir3,w3\n";
    for (int j=0; j<records; ++j) {
        for (int i=0; i<12; ++i) box.sweep(source, beta, outer);
        const int origin = int(n*labels.uniform());
        const int twist = seam * (labels.uniform() < .5 ? -1 : 1);
        Fields reflected;
        if (twist < 0) reflected = source_axes(source, side, n, {-1,1,false});
        const Fields& root = twist < 0 ? reflected : source;
        std::cout << j << ',' << origin << ',' << twist << ','
                  << box.action(source)/(6.*n*side*side*side);
        for (int i=0; i<4; ++i) {
            const int shift = int(3*labels.uniform()), dir = labels.uniform() < .5 ? -1 : 1;
            const auto part = shifted(arm.extract(root,n,origin+i*k,1,twist),side,shift);
            std::cout << ',' << shift << ',' << dir << ',' << proposal(arm,part,dir,stages,inner);
        }
        std::cout << '\n';
    }
}
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "check") {
        double error = cyclic::verify();
        std::cout << std::setprecision(17) << error << '\n';
        return error > 1e-9;
    }
    if (argc == 5 && std::string(argv[1]) == "run") {
        cyclic::run(std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]));
        return 0;
    }
    throw std::invalid_argument("check | run side seam chain");
}
