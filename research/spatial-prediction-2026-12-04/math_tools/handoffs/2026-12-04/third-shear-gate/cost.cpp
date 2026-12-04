// Same old layer and two inner-time endpoints as the published three-word reader.
#include "magnetic-lib.hpp"

namespace {
using namespace magnetic37;
constexpr int samples = 4;
constexpr int positions = 4;
constexpr U64 outer_seed_base = 681924130527841ULL;
constexpr U64 inner_seed_base = 870431566218049ULL;

Output measure_cost(const Geometry& geometry, const Lattice& slab, const Field& field,
                    int chain, int frame) {
    Output out{};
    for (int k = 0; k < positions; ++k) {
        const int t = (chain + frame) % 72 + 72 * k;
        const int old = (chain + frame + k) % l;
        const Plane p(old);
        const auto edges = active_edges(old);
        const auto start = restrict_time(field, t);
        const auto raw = whole(three_words(geometry, slab, start, half, p).raw);
        add(out, 18, raw, raw, 1.0 / positions);
        std::array<Local, samples> sites{};
        std::array<Word, samples> planes{};
        for (int b = 0; b < samples; ++b) {
            const U64 index = ((24ULL * chain + frame) * positions + k) * samples + b;
            Random rng(mix(inner_seed_base + 1000000007ULL * l + index));
            auto end = start;
            for (int step = 1; step <= 22; ++step) {
                update(slab, end, edges, rng);
                if (step < 8 || step % 2 != 0) continue;
                const auto read = three_words(geometry, slab, end, half, p).integral;
                for (int x = 0; x < area; ++x)
                    for (int s = 0; s < 3; ++s) sites[b][x][s] += read[x][s] / 8;
            }
            if (b == 0 && frame == 0) support_audit(start, end, edges);
            planes[b] = whole(sites[b]);
            add(out, 6, planes[b], planes[b], 1.0 / (positions * samples));
        }
        constexpr double weight = 1.0 / (positions * samples * (samples - 1));
        for (int a = 0; a < samples; ++a) for (int b = 0; b < samples; ++b) {
            if (a == b) continue;
            add(out, 0, planes[a], planes[b], weight);
            for (int x = 0; x < area; ++x) add(out, 12, sites[a][x], sites[b][x], weight / area);
        }
    }
    const auto id = paired::field_id(field);
    out[24] = positions * samples * 8;
    out[25] = id[0];
    out[26] = id[1];
    return out;
}
}

int main(int argc, char** argv) {
    using namespace magnetic37;
    if (argc != 3) return 2;
    const int chain = std::stoi(argv[1]), frames = std::stoi(argv[2]);
    if (chain < 0 || chain >= 24 || frames < 1 || frames > 24) return 2;
    Geometry geometry(l);
    Lattice full(l, nt, true), slab(l, width, false);
    Random random(outer_seed_base + paired::stream_offset(l, chain));
    auto f = full.initialize(random, chain % 2);
    for (int i = 0; i < 320; ++i) full.sweep(f, beta, random);
    for (int i = 0; i < frames; ++i) {
        for (int j = 0; j < 5; ++j) full.sweep(f, beta, random);
        const auto row = measure_cost(geometry, slab, f, chain, i);
        std::cout.write(reinterpret_cast<const char*>(row.data()), sizeof(row));
    }
    return std::cout.good() ? 0 : 3;
}
