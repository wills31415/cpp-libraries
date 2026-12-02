// wsl::rational (design/interfaces.md, décisions 59, 60, 62 et 74) : forme réduite, corps
// (opérations, inverses), conversions exactes depuis double, et arrondi correct vers double et
// float comparé aux opérations d'IEEE 754 (x op y, correctement arrondi par le matériel) et à
// l'accumulateur long ; refus ; à la compilation.
#include <wsl/floating_point_arithmetic.hpp>
#include <wsl/numbers/rational.hpp>

#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>

using wsl::integer;
using wsl::rational;

static_assert(rational(2, 4) == rational(1, 2) && rational(1, -3).denominator() == 3 && rational(1, -3).numerator() == -1);
static_assert(rational(1, 3) + rational(1, 6) == rational(1, 2) && rational(1, 3) * 3 == 1);
static_assert(integer(1) / 3 == rational(1, 3) && rational(3, 4) / rational(3, 2) == rational(1, 2));
static_assert(rational(0.5) == rational(1, 2) && rational(-0x1p-1074).denominator() == integer(2).pow(1074));
static_assert(static_cast<double>(rational(1, 3)) == 1.0 / 3 && static_cast<float>(rational(1, 3)) == 1.0f / 3);
static_assert(floor(rational(-7, 2)) == -4 && ceil(rational(-7, 2)) == -3 && rational(2, 3).pow(-2) == rational(9, 4));
static_assert(rational(1, 3) < rational(1, 2) && rational(-1, 2) < 0);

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

    // Un double fini aux bits aléatoires (sous-normaux compris).
    double random_double(splitmix64& g)
    {
        for (;;)
        {
            double const x = std::bit_cast<double>(g());
            if (std::isfinite(x))
                return x;
        }
    }
}

int main()
{
    splitmix64 g{75};
    for (int i = 0; i < 20000; ++i)
    {
        double x = random_double(g), y = random_double(g);
        if (i % 2)
            y = std::ldexp(y, -std::ilogb(y) + std::ilogb(x) + static_cast<int>(g() % 120) - 60);   // exposants voisins
        if (!std::isfinite(y))
            continue;
        rational const a(x), b(y);
        assert(same(static_cast<double>(a), x) && rational(static_cast<double>(a)) == a);       // aller-retour exact
        // Arrondis corrects d'IEEE 754 : x + y, x × y, x / y, et la somme exacte de l'accumulateur.
        if (std::isfinite(x * y))
            assert(same(static_cast<double>(a * b), x * y) || (x * y == 0 && static_cast<double>(a * b) == 0));
        if (y != 0 && std::isfinite(x / y))
            assert(same(static_cast<double>(a / b), x / y) || (x / y == 0 && static_cast<double>(a / b) == 0));
        if (std::isfinite(x + y))
            assert(static_cast<double>(a + b) == x + y && static_cast<double>(a + b) == wsl::floating_point_arithmetic::sum(std::array{x, y}));
        assert(std::bit_cast<std::uint32_t>(static_cast<float>(a)) == std::bit_cast<std::uint32_t>(static_cast<float>(x)));
        // Corps : (a + b) − b = a, (a b) / b = a, a + (−a) = 0.
        assert((a + b) - b == a && a + (-a) == 0 && (b.is_zero() || (a * b) / b == a));
        assert((a < b) == (x < y) && (a == b) == (x == y));
    }
    // Réduction, signes, puissances, débordements.
    rational const third(1, 3);
    assert(third.pow(5) == rational(1, 243) && to_string(rational(-6, 4)) == "-3/2" && to_string(rational(5)) == "5");
    assert(static_cast<double>(rational(integer(10).pow(400), 3)) == std::numeric_limits<double>::infinity());
    assert(static_cast<double>(rational(1, integer(10).pow(400))) == 0);
    assert(static_cast<double>(rational(1, integer(2).pow(1075)) * 3) == 0x1p-1073);   // 1,5 · 2^-1074 : égalité, au pair
    assert(static_cast<double>(rational(5, integer(2).pow(1076))) == 0x1p-1074);       // 1,25 · 2^-1074
    bool refused = false;
    try { (void)rational(1, 0); } catch (std::domain_error const&) { refused = true; }
    assert(refused);
    refused = false;
    try { (void)rational(std::nan("")); } catch (std::domain_error const&) { refused = true; }
    assert(refused);
    refused = false;
    try { (void)(third / 0); } catch (std::domain_error const&) { refused = true; }
    assert(refused);
    std::puts("numbers.rational : OK");
}
