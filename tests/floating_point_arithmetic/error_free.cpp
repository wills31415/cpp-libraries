// Transformations exactes (design/interfaces.md, décision 66) : two_sum, fast_two_sum,
// two_product en float et en double, vérifiées exactement par l'accumulateur long (somme exacte
// de doubles et de produits), aux deux voies de two_product (fma matérielle ou Dekker) et à la
// compilation.
#include <wsl/floating_point_arithmetic.hpp>

#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>

namespace fpa = wsl::floating_point_arithmetic;
using wsl::floating_point_arithmetic::detail::long_accumulator;

static_assert([] {
    auto const [s, e] = fpa::two_sum(1.0, 0x1p-60);
    return s == 1.0 && e == 0x1p-60;
}());
static_assert([] {
    auto const [p, e] = fpa::two_product(1 + 0x1p-30, 1 + 0x1p-30);
    return p == 1 + 0x1p-29 && e == 0x1p-60;
}());
static_assert([] {
    auto const [p, e] = fpa::two_product(1 + 0x1p-12f, 1 + 0x1p-12f);
    return p == 1 + 0x1p-11f && e == 0x1p-24f;
}());
static_assert([] {
    auto const [p, e] = fpa::two_product(0x1.8p1000, 1 + 0x1p-52);   // facteur au-delà de 2^995
    return p == 0x1.8p1000 * (1 + 0x1p-52) && e == -0x1p947;   // 1,5 + 2⁻⁵² + 2⁻⁵³ : égalité, au pair
}());
static_assert(fpa::unfused_mul(3.0, 0.5) == 1.5);

namespace
{
    struct splitmix64
    {
        std::uint64_t s;
        std::uint64_t operator()()
        {
            std::uint64_t z = (s += 0x9e3779b97f4a7c15);
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9;
            z = (z ^ (z >> 27)) * 0x94d049bb133111eb;
            return z ^ (z >> 31);
        }
    };

    // Un double fini d'exposant dans [lo, hi].
    double random_double(splitmix64& g, int lo, int hi)
    {
        std::uint64_t const b = g();
        int const e = lo + static_cast<int>(b % static_cast<std::uint64_t>(hi - lo + 1));
        double const m = 1 + static_cast<double>(g() >> 12) * 0x1p-52;
        return (b >> 63 ? -1 : 1) * std::ldexp(m, e);
    }
}

int main()
{
    splitmix64 g{66};
    for (int i = 0; i < 300000; ++i)
    {
        double const a = random_double(g, -500, 500), b = random_double(g, -500, 500);
        auto const [s, e] = fpa::two_sum(a, b);
        assert(s == a + b);
        long_accumulator t;
        t.add(a);
        t.add(b);
        t.add(-s);
        t.add(-e);
        assert(t.sign() == 0);
        if (std::fabs(a) >= std::fabs(b))
        {
            auto const [s2, e2] = fpa::fast_two_sum(a, b);
            assert(s2 == s && e2 == e);
        }
        // Produits : exposants de somme ≥ −969, facteurs grands compris.
        double const c = random_double(g, -480, 1000);
        int const top = 1021 - fpa::exponent(c);
        double const d = random_double(g, -480, top > 1000 ? 1000 : top);
        if (fpa::exponent(c) + fpa::exponent(d) >= -969 && std::isfinite(c * d))
        {
            auto const [p, f] = fpa::two_product(c, d);
            assert(p == c * d);
            long_accumulator u;
            u.add_product(c, d);
            u.add(-p);
            u.add(-f);
            assert(u.sign() == 0);
        }
        float const x = static_cast<float>(random_double(g, -40, 40)), y = static_cast<float>(random_double(g, -40, 40));
        auto const [pf, ef] = fpa::two_product(x, y);
        assert(static_cast<double>(pf) + static_cast<double>(ef) == static_cast<double>(x) * static_cast<double>(y));
        auto const [sf, sef] = fpa::two_sum(x, y);
        long_accumulator w;
        w.add(x);
        w.add(y);
        w.add(-static_cast<double>(sf));
        w.add(-static_cast<double>(sef));
        assert(w.sign() == 0);
    }
    std::puts("floating_point_arithmetic.error_free : OK");
}
