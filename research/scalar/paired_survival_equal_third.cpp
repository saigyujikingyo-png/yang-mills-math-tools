// Reuse the audited Wilson fields, tree gauges, label measure and switching kernel.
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

namespace equal_third {
using namespace frozen;
using namespace frozen::orbit;

void sample(int side, int chain, int warm, int records, int stride, int stages, int stratum) {
    if ((side != 3 && side != 6) || chain < 0 || warm < 0 || records < 1 ||
        stride < 1 || stages < 1 || stratum < 0 || stratum > 2)
        throw std::invalid_argument("invalid run settings");
    const int unit = side / 3, period = 16 * unit;
    const double beta = side == 3 ? 2.299188 : 2.510363;
    const std::uint64_t seed = 1406324731909ULL + 1847549ULL * side
                             + 376127ULL * chain + 148917121ULL * stratum;
    Random outer(seed), inner(seed + 19173441), labels(seed + 54417791);
    slice::Box box(side, period, unit, stratum);
    auto root = box.initial(outer, chain % 2);
    Arm early(side, 3 * unit, beta), late(side, 7 * unit, beta);
    for (int k = 0; k < warm; ++k) box.sweep(root, beta, outer);
    std::cout << std::setprecision(17)
              << "# side " << side << " N " << period << " beta " << beta
              << " chain " << chain << " seed " << seed << " warm " << warm
              << " hot " << chain % 2 << " records " << records << " stride " << stride
              << " stages " << stages << " stratum " << stratum << " early " << 3 * unit
              << " late " << 7 * unit << " middle " << 2 * unit << '\n'
              << "root,origin,label,plaquette,early_left_a,early_left_b,early_left_loss,"
              << "early_right_a,early_right_b,early_right_loss,late_left_a,late_left_b,"
              << "late_left_loss,late_right_a,late_right_b,late_right_loss,right_label,sx,sy,swap\n";
    for (int record = 0; record < records; ++record) {
        for (int k = 0; k < stride; ++k) box.sweep(root, beta, outer);
        const int origin = int(period * labels.uniform());
        auto draw = select_labels(stratum, labels);
        const int dx = xshift(draw.right) - xshift(draw.left);
        const int dy = yshift(draw.right) - yshift(draw.left);
        Fields laboratory;
        if (stratum) laboratory = source_axes(root, side, period, draw.orientation);
        const Fields& field = stratum ? laboratory : root;
        std::cout << record << ',' << origin << ',' << draw.left << ','
                  << box.action(root) / (6. * period * side * side * side);
        for (Arm* arm : {&early, &late}) for (int direction : {1, -1}) {
            auto segment = arm->extract(field, period, origin, direction, dx, dy);
            auto value = arm->observe(segment, direction == 1 ? draw.left : draw.right, stages, inner);
            for (double x : value) std::cout << ',' << x;
        }
        std::cout << ',' << draw.right << ',' << draw.orientation.sx << ','
                  << draw.orientation.sy << ',' << draw.orientation.swap << '\n';
    }
}

double verify() {
    Random rng(579260327);
    double error = 0;
    for (int side : {3, 6}) {
        const int unit = side / 3, period = 16 * unit, width = 7 * unit, middle_width = 2 * unit;
        for (int cut : {3 * unit, width})
            error = std::max(error, Arm(side, cut, 2.4).check(rng, side, cut));
        Arm arm(side, width, 2.4), bridge(side, middle_width, 2.4);
        const int volume = side * side * side;
        for (int stratum = 0; stratum < 3; ++stratum) {
            slice::Box box(side, period, unit, stratum);
            auto root = box.initial(rng, true);
            for (int origin = 0; origin < period; ++origin) {
                auto draw = select_labels(stratum, rng);
                auto lab = source_axes(root, side, period, draw.orientation);
                int dx = xshift(draw.right) - xshift(draw.left), dy = yshift(draw.right) - yshift(draw.left);
                auto left = arm.extract(lab, period, origin, 1, dx, dy);
                auto right = arm.extract(lab, period, origin, -1, dx, dy);
                auto center = bridge.extract(lab, period, origin + width, 1, dx, dy);
                for (int v = 0; v < volume; ++v) for (int mu = 1; mu < 4; ++mu) {
                    int spatial = 2 * (4 * v + mu);
                    int end = spatial + 8 * volume * width;
                    if (left[end] != center[spatial] ||
                        right[end] != center[spatial + 8 * volume * middle_width])
                        throw std::logic_error("middle segment endpoint mismatch");
                }
                double reconstructed = arm.action(left) + arm.action(right) + bridge.action(center)
                                     + arm.magnetic_boundary(left, 0)
                                     + arm.magnetic_boundary(left, width) + arm.magnetic_boundary(right, width);
                error = std::max(error, std::abs(reconstructed - box.action(root)));
            }
        }
    }
    return error;
}
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "check") {
        double error = equal_third::verify();
        std::cout << std::setprecision(17) << error << '\n';
        return error > 1e-9;
    }
    if (argc == 9 && std::string(argv[1]) == "run") {
        equal_third::sample(std::stoi(argv[2]), std::stoi(argv[3]), std::stoi(argv[4]),
                            std::stoi(argv[5]), std::stoi(argv[6]), std::stoi(argv[7]), std::stoi(argv[8]));
        return 0;
    }
    throw std::invalid_argument("check | run side chain warm records stride stages stratum");
}
