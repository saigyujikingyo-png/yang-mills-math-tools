// SU(2) conditional integrals on one spatial plaquette. Based on the
// pinned rectangle.cpp in wilson-inputs.zip. Axis slots integrate the
// two links parallel to the indicated axis jointly with the face action.
namespace local_tile {
constexpr int degree = 22, depth = 52;
using Modes = std::array<double, degree + 2>;

Modes ratios(double r) {
    Modes c{};
    double next = 0;
    for (int j = depth; j > 0; --j) {
        next = r / (2 * (j + 1) + r * next);
        if (j <= degree + 1) c[j] = next;
    }
    c[0] = 1;
    for (int j = 2; j <= degree + 1; ++j) c[j] *= c[j - 1];
    return c;
}

const Modes coefficients = [] {
    Modes d = ratios(beta);
    for (int j = 1; j <= degree + 1; ++j) d[j] *= j + 1;
    return d;
}();

struct Tile {
    std::array<Q, 4> detour{}, integrated{};
    double face = 0, face4 = 0;
    std::array<double, 2> axis{};
};

std::array<Q, 4> detours(const std::array<Q, 4>& u) {
    const Q ab = mul(u[0], u[1]), dc = mul(u[3], u[2]);
    return {mul(dc, inverse(u[1])), mul(inverse(u[0]), dc),
            mul(inverse(u[3]), ab), mul(ab, inverse(u[2]))};
}

double face(const std::array<Q, 4>& u) {
    return dot(mul(u[0], u[1]), mul(u[3], u[2]));
}

Tile tile(const std::array<Q, 4>& u, const std::array<Q, 4>& staples, bool smooth) {
    Tile out;
    out.detour = detours(u);
    out.face = dot(u[0], out.detour[0]);
    if (!smooth) {
        out.integrated = out.detour;
        out.face4 = out.face;
        out.axis = {out.face, out.face};
        return out;
    }
    std::array<Q, 4> poles{};
    std::array<Modes, 4> c{};
    for (int e = 0; e < 4; ++e) {
        for (int k = 0; k < 4; ++k) poles[e][k] = staples[e][k] - out.detour[e][k];
        const double norm = std::sqrt(dot(poles[e], poles[e]));
        c[e] = ratios(beta * norm);
        if (norm > 0) for (auto& value : poles[e]) value /= norm;
        else poles[e] = identity;
    }
    const auto paths = detours(poles);
    std::array<double, 7> angle{}, prev{}, cur{}, denom{}, axial{};
    std::array<double, 4> deriv_prev{}, deriv{}, trans{};
    for (int e = 0; e < 4; ++e) angle[e] = dot(u[e], paths[e]);
    angle[4] = face(poles);
    angle[5] = face({poles[0], u[1], poles[2], u[3]});
    angle[6] = face({u[0], poles[1], u[2], poles[3]});
    cur.fill(1);
    denom.fill(1);
    axial.fill(coefficients[1] / 2);
    for (int j = 1; j <= degree; ++j) {
        const double ab = c[0][j] * c[1][j], cd = c[2][j] * c[3][j];
        const std::array<double, 7> weight = {c[1][j] * cd, c[0][j] * cd,
            ab * c[3][j], ab * c[2][j], ab * cd, c[0][j] * c[2][j], c[1][j] * c[3][j]};
        for (int e = 0; e < 7; ++e) {
            if (e < 4) {
                const double derivative = 2 * (cur[e] + angle[e] * deriv[e]) - deriv_prev[e];
                deriv_prev[e] = deriv[e];
                deriv[e] = derivative;
                trans[e] += weight[e] * coefficients[j] * derivative;
            }
            const double next = 2 * angle[e] * cur[e] - prev[e];
            prev[e] = cur[e];
            cur[e] = next;
            denom[e] += weight[e] * coefficients[j] * next;
            axial[e] += weight[e] * (coefficients[j - 1] + coefficients[j + 1]) * next / 2;
        }
    }
    for (int e = 0; e < 7; ++e)
        if (!(denom[e] > .009) || std::abs(axial[e]) > denom[e] + 1.e-12)
            throw std::runtime_error("conditional plaquette integral is out of range");
    for (int e = 0; e < 4; ++e) for (int k = 0; k < 4; ++k)
        out.integrated[e][k] = axial[e] / denom[e] * u[e][k]
            + trans[e] / (beta * denom[e]) * (paths[e][k] - angle[e] * u[e][k]);
    out.face4 = axial[4] / denom[4];
    out.axis = {axial[5] / denom[5], axial[6] / denom[6]};
    return out;
}
} // namespace local_tile
