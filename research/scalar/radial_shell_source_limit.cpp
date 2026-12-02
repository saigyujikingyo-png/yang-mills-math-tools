// Haar conditional-variance controls for the exact observed coarse-cube function.
#define YM_RADIAL_PROFILE_NO_MAIN
#include "radial_shell_wilson_profile.cpp"

using Cube = radial::Paths::Local;
using Marks = std::array<double, 2>;

Marks marks(const radial::Paths& paths, const Cube& cube) {
    Cube smoothed;
    paths.smooth(cube, smoothed);
    return {paths.energy(smoothed), paths.energy(cube)};
}

int main() {
    const radial::Paths paths;
    constexpr int batches = 24;
    constexpr int samples = 16384;
    std::cout << "batch,k,smoothed,raw\n" << std::setprecision(16);
    for (int batch = 0; batch < batches; ++batch) {
        Random rng(81093017ULL + 104729ULL * batch);
        std::array<Marks, 5> totals{};
        for (int trial = 0; trial < samples; ++trial) {
            Cube a, b;
            for (int edge = 0; edge < 32; ++edge) {
                a[edge] = rng.haar();
                b[edge] = rng.haar();
            }
            const auto left = marks(paths, a);
            const auto right = marks(paths, b);
            for (int d = 0; d < 2; ++d) {
                const double delta = left[d] - right[d];
                totals[4][d] += .5 * delta * delta;
            }
            for (int k : {2, 3}) {
                Cube a_shared = b;
                Cube b_shared = a;
                for (int edge = 0; edge < 32; ++edge) {
                    if (paths.vertex[edge] < (1 << k) && paths.axis[edge] < k) {
                        a_shared[edge] = a[edge];
                        b_shared[edge] = b[edge];
                    }
                }
                const auto clone_a = marks(paths, a_shared);
                const auto clone_b = marks(paths, b_shared);
                for (int d = 0; d < 2; ++d) {
                    totals[k][d] += .5 * (left[d] - clone_b[d]) * (clone_a[d] - right[d]);
                }
            }
        }
        for (int k : {2, 3, 4}) {
            std::cout << batch << ',' << k << ',' << totals[k][0] / samples
                      << ',' << totals[k][1] / samples << '\n';
        }
    }
}
