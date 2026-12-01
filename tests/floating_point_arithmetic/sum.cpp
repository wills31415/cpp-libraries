// Somme correctement arrondie (design/interfaces.md, décision 66) : encadrement exact dans les
// directions dirigées, voisinage de l'arrondi au plus proche, grand accumulateur (mêmes bits),
// zéros signés, valeurs spéciales, float, et à la compilation.
#include <wsl/floating_point_arithmetic.hpp>

#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <ranges>
#include <vector>

namespace fpa = wsl::floating_point_arithmetic;
using wsl::floating_point_arithmetic::detail::long_accumulator;

static_assert(fpa::sum(std::array{1e100, 1.0, -1e100}) == 1.0);
static_assert(fpa::sum(std::array{1.0, 0x1p-60}, fpa::toward_positive) == 1 + 0x1p-52);
static_assert(fpa::sum(std::array{1.0f, 0x1p-40f}, fpa::toward_negative) == 1.0f);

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

    bool same(double a, double b) { return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b); }

    // Signe de (somme exacte de v) − r.
    int gap(std::vector<double> const& v, double r)
    {
        long_accumulator s;
        for (double x : v)
            s.add(x);
        s.add(-r);
        return s.sign();
    }
}

int main()
{
    splitmix64 g{52};
    for (int n : {1, 2, 3, 10, 100, 1000, 20000})
        for (int trial = 0; trial < (n > 1000 ? 3 : 200); ++trial)
        {
            std::vector<double> v(static_cast<std::size_t>(n));
            for (double& x : v)
                x = std::ldexp(static_cast<double>(static_cast<std::int64_t>(g())) * 0x1p-63, static_cast<int>(g() % 200) - 100);
            if (trial % 3 == 0)
                v.push_back(-fpa::sum(v));                       // somme presque nulle
            double const up = fpa::sum(v, fpa::toward_positive), down = fpa::sum(v, fpa::toward_negative);
            double const near = fpa::sum(v), zero = fpa::sum(v, fpa::toward_zero);
            assert(gap(v, up) <= 0 && gap(v, down) >= 0);
            assert(up == down ? gap(v, up) == 0 : (fpa::successor(down) == up && gap(v, up) < 0 && gap(v, down) > 0));
            assert(near == up || near == down);
            assert(zero == (down >= 0 ? down : up) || (down < 0 && up > 0));
            // Chemin court (suite sans taille connue) : mêmes bits que le grand accumulateur.
            auto unsized = v | std::views::filter([](double) { return true; });
            assert(same(fpa::sum(unsized), near) && same(fpa::sum(unsized, fpa::toward_negative), down));
        }
    // Zéros signés, spéciaux, somme vide.
    double const inf = std::numeric_limits<double>::infinity();
    assert(same(fpa::sum(std::vector<double>{}), 0.0));
    assert(same(fpa::sum(std::array{1.0, -1.0}, fpa::toward_negative), -0.0) && same(fpa::sum(std::array{1.0, -1.0}), 0.0));
    assert(same(fpa::sum(std::array{0.0, 0.0}, fpa::toward_negative), 0.0) && same(fpa::sum(std::array{-0.0, -0.0}), -0.0));
    assert(fpa::sum(std::array{inf, 1.0}, fpa::toward_negative) == inf && std::isnan(fpa::sum(std::array{inf, -inf})));
    double const big = std::numeric_limits<double>::max();
    assert(fpa::sum(std::array{big, big}) == inf && fpa::sum(std::array{big, big}, fpa::toward_zero) == big);
    std::puts("floating_point_arithmetic.sum : OK");
}
