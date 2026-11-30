// Délai : 600
// Rationnels exacts et leur arrondi correct (design/interfaces.md, décision 57). Référence
// indépendante : la division, le produit, la somme IEEE et fma sont correctement arrondis (au
// plus proche, pair), sous-normaux et débordements compris.
#include <wsl/probability/detail/exact.hpp>

#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <random>

namespace
{
    using wsl::probability::detail::exact_rational;
    bool same(double a, double b) { return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b); }
    bool same(float a, float b) { return std::bit_cast<std::uint32_t>(a) == std::bit_cast<std::uint32_t>(b); }
    auto const R = [](auto x) { return exact_rational::of(x); };

    // Exposant dans [−spread, spread] ∩ [−1074, 1023] : toujours fini (sous-normaux compris).
    double random_double(std::mt19937_64& g, int spread)
    {
        std::uniform_real_distribution<double> u(1.0, 2.0);
        int const lo = spread > 1074 ? -1074 : -spread, hi = spread > 1023 ? 1023 : spread;
        double const x = std::ldexp(u(g), lo + static_cast<int>(g() % static_cast<unsigned>(hi - lo + 1)));
        return (g() & 1) ? -x : x;
    }
}

int main()
{
    std::mt19937_64 g(57);
    for (int c = 0; c < 20000; ++c)
    {
        int const spread = c % 3 == 0 ? 1100 : c % 3 == 1 ? 60 : 4;   // débordements, sous-normaux ; ordinaires
        double const a = random_double(g, spread), b = random_double(g, spread), z = random_double(g, spread);
        volatile double const va = a, vb = b;
        assert(same((R(a) / R(b)).rounded<double>(), va / vb));
        assert(same((R(a) * R(b)).rounded<double>(), va * vb));
        assert(same((R(a) + R(b)).rounded<double>(), va + vb) || va + vb == 0);
        assert(same((R(a) * R(b) + R(z)).rounded<double>(), std::fma(a, b, z)) || std::fma(a, b, z) == 0);
        float const fa = static_cast<float>(a), fb = static_cast<float>(b);
        volatile float const vfa = fa, vfb = fb;
        if (std::isfinite(fa) && std::isfinite(fb) && fa != 0 && fb != 0)
            assert(same((R(fa) / R(fb)).rounded<float>(), vfa / vfb));
    }
    // Égalités : au plus proche pair ; entiers ; zéro.
    assert((R(1.0) + R(0x1p-53)).rounded<double>() == 1.0 && (R(1.0) + R(0x1.8p-52)).rounded<double>() == 1.0 + 0x1p-51);
    assert((R(std::int64_t(1)) / R(std::int64_t(3))).rounded<double>() == 1.0 / 3 && (R(std::int64_t(-7)) / R(std::int64_t(2))).rounded<float>() == -3.5f);
    assert((R(0x1p-1074) / R(2.0)).rounded<double>() == 0 && (R(0x1.8p-1074) / R(1.0)).rounded<double>() == 0x1p-1073);
    assert((R(0x1p1023) * R(4.0)).rounded<double>() == std::numeric_limits<double>::infinity());
    assert((R(2.0) - R(2.0)).rounded<double>() == 0 && !std::signbit((R(2.0) - R(2.0)).rounded<double>()));
    static_assert((exact_rational::of(1.0) / exact_rational::of(10.0)).rounded<double>() == 0.1);
    std::puts("probability.exact_rational : OK");
}
