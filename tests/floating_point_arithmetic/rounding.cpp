// Arrondis dirigés (design/interfaces.md, décision 66) : add, subtract, multiply, divide, sqrt,
// round<float>, dans les quatre directions, comparés au processeur réglé dans le mode d'arrondi
// correspondant (<cfenv>, opérandes volatils : une référence indépendante), en float et en double,
// sur des valeurs tirées dans toute l'étendue des exposants (sous-normaux, débordements) et des
// valeurs spéciales ; et à la compilation.
#include <wsl/floating_point_arithmetic.hpp>

#include <bit>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>

namespace fpa = wsl::floating_point_arithmetic;

static_assert(fpa::add(1.0, 0x1p-60, fpa::toward_positive) == 1 + 0x1p-52);
static_assert(fpa::add(1.0, 0x1p-60, fpa::toward_negative) == 1.0 && fpa::add(1.0, 0x1p-60) == 1.0);
static_assert(fpa::add(-1.0, -0x1p-60, fpa::toward_zero) == -1.0 && fpa::add(-1.0, -0x1p-60, fpa::toward_negative) == -1 - 0x1p-52);
static_assert(fpa::multiply(1.0 / 3, 3.0, fpa::toward_positive) == 1.0 && fpa::multiply(1.0 / 3, 3.0, fpa::toward_negative) == 1 - 0x1p-53);
static_assert(fpa::divide(1.0, 3.0, fpa::toward_positive) == fpa::successor(fpa::divide(1.0, 3.0, fpa::toward_negative)));
static_assert(fpa::sqrt(2.0, fpa::toward_negative) == 0x1.6a09e667f3bccp0 && fpa::sqrt(2.0, fpa::toward_positive) == 0x1.6a09e667f3bcdp0);
static_assert(fpa::round<float>(1 + 0x1p-40, fpa::toward_positive) == 1 + 0x1p-23f);
static_assert(std::bit_cast<std::uint64_t>(fpa::subtract(1.0, 1.0, fpa::toward_negative)) == std::bit_cast<std::uint64_t>(-0.0));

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

    template <class T>
    bool same(T a, T b)
    {
        using U = std::conditional_t<sizeof(T) == 8, std::uint64_t, std::uint32_t>;
        return (a != a && b != b) || std::bit_cast<U>(a) == std::bit_cast<U>(b);
    }

    int const modes[] = {FE_TONEAREST, FE_TOWARDZERO, FE_UPWARD, FE_DOWNWARD};
    int failures = 0;

    // Le résultat du processeur dans le mode m : opérandes et résultat volatils, rien n'est plié.
    template <class T, class Op>
    T hardware(int m, T a, T b, Op op)
    {
        volatile T va = a, vb = b;
        std::fesetround(m);
        volatile T r = op(T(va), T(vb));
        std::fesetround(FE_TONEAREST);
        return r;
    }

    template <class T, class D>
    void compare(int m, T a, T b, D d)
    {
        auto report = [&](char const* name, T got, T want) {
            if (!same(got, want) && ++failures <= 20)
                std::printf("%s(%a, %a) mode %d : %a, attendu %a\n", name, double(a), double(b), m, double(got), double(want));
        };
        report("add", fpa::add(a, b, d), hardware(m, a, b, [](T x, T y) { return x + y; }));
        report("subtract", fpa::subtract(a, b, d), hardware(m, a, b, [](T x, T y) { return x - y; }));
        report("multiply", fpa::multiply(a, b, d), hardware(m, a, b, [](T x, T y) { return x * y; }));
        report("divide", fpa::divide(a, b, d), hardware(m, a, b, [](T x, T y) { return x / y; }));
        report("sqrt", fpa::sqrt(a, d), hardware(m, a, b, [](T x, T) { return std::sqrt(x); }));
        if constexpr (sizeof(T) == 8)
            report("round<float>", T(fpa::round<float>(a, d)), T(hardware(m, a, b, [](double x, double) { return double(static_cast<float>(x)); })));
    }

    template <class T>
    void all_modes(T a, T b)
    {
        compare(modes[0], a, b, fpa::to_nearest);
        compare(modes[1], a, b, fpa::toward_zero);
        compare(modes[2], a, b, fpa::toward_positive);
        compare(modes[3], a, b, fpa::toward_negative);
    }

    // Un flottant de bits aléatoires, de préférence fini, avec des exposants proches de ceux de x
    // une fois sur deux (annulations, quotients et produits voisins de 1).
    template <class T>
    T random_value(splitmix64& g)
    {
        if constexpr (sizeof(T) == 8)
            return std::bit_cast<double>(g());
        else
            return std::bit_cast<float>(static_cast<std::uint32_t>(g()));
    }
}

int main()
{
    splitmix64 g{1788};
    for (int i = 0; i < 100000; ++i)
    {
        double a = random_value<double>(g), b = random_value<double>(g);
        if (i % 2)
            b = a * (1 + std::ldexp(static_cast<double>(g() >> 40), -30));   // voisins
        all_modes(a, b);
        float x = random_value<float>(g), y = random_value<float>(g);
        if (i % 2)
            y = x * (1 + std::ldexp(static_cast<float>(g() >> 52), -15));
        all_modes(x, y);
    }
    // Débordement (à l'exécution : GCC refuse un infini dans une évaluation constante).
    assert(fpa::multiply(std::numeric_limits<double>::max(), 2.0, fpa::toward_zero) == std::numeric_limits<double>::max());
    double const sd[] = {0.0, -0.0, 1.0, -1.0, 3.0, 0x1p-1074, -0x1p-1074, 0x1p-1022, 0x1.8p-1023, 1 + 0x1p-52,
                         std::numeric_limits<double>::max(), -std::numeric_limits<double>::max(),
                         std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(), std::nan("")};
    for (double a : sd)
        for (double b : sd)
            all_modes(a, b);
    float const sf[] = {0.0f, -0.0f, 1.0f, 3.0f, 0x1p-149f, 0x1p-126f, std::numeric_limits<float>::max(),
                        std::numeric_limits<float>::infinity(), -std::numeric_limits<float>::infinity()};
    for (float a : sf)
        for (float b : sf)
            all_modes(a, b);
    if (failures)
    {
        std::printf("floating_point_arithmetic.rounding : %d écarts\n", failures);
        return 1;
    }
    std::puts("floating_point_arithmetic.rounding : OK");
}
