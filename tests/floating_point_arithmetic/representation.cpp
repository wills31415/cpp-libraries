// Représentation (design/interfaces.md, décision 66) : exponent, ulp, successor, predecessor,
// comparés à <cmath> (ilogb, nextafter), qui sont exacts pour ces opérations, et à la compilation.
#include <wsl/floating_point_arithmetic.hpp>

#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>

namespace fpa = wsl::floating_point_arithmetic;

static_assert(fpa::exponent(6.0) == 2 && fpa::exponent(1.0) == 0 && fpa::exponent(0.75) == -1);
static_assert(fpa::exponent(0x1p-1074) == -1074 && fpa::exponent(0x1p-149f) == -149);
static_assert(fpa::exponent(std::numeric_limits<double>::max()) == 1023);
static_assert(fpa::exponent(0.0) == std::numeric_limits<int>::min());
static_assert(fpa::ulp(1.0) == 0x1p-52 && fpa::ulp(1.0f) == 0x1p-23f && fpa::ulp(-3.0) == 0x1p-51);
static_assert(fpa::ulp(0.0) == 0x1p-1074 && fpa::ulp(0x1p-1030) == 0x1p-1074 && fpa::ulp(0x1p-1022) == 0x1p-1074);
static_assert(fpa::ulp(std::numeric_limits<double>::max()) == 0x1p971);
static_assert(fpa::successor(1.0) == 1 + 0x1p-52 && fpa::predecessor(1.0) == 1 - 0x1p-53);
static_assert(fpa::successor(0.0) == 0x1p-1074 && fpa::successor(-0.0) == 0x1p-1074);
static_assert(fpa::successor(std::numeric_limits<double>::max()) == std::numeric_limits<double>::infinity());
static_assert(fpa::successor(-std::numeric_limits<double>::infinity()) == -std::numeric_limits<double>::max());
static_assert(fpa::predecessor(0x1p-1074) == 0 && fpa::successor(-1.0f) == -1 + 0x1p-24f);
static_assert(fpa::binary_format<float> && fpa::binary_format<double> && !fpa::binary_format<long double>);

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
        return std::bit_cast<std::conditional_t<sizeof(T) == 8, std::uint64_t, std::uint32_t>>(a)
            == std::bit_cast<std::conditional_t<sizeof(T) == 8, std::uint64_t, std::uint32_t>>(b);
    }

    template <class T, class U>
    void check(T x)
    {
        T const inf = std::numeric_limits<T>::infinity();
        if (std::isnan(x))
        {
            assert(std::isnan(fpa::successor(x)) && std::isnan(fpa::predecessor(x)) && std::isnan(fpa::ulp(x)));
            return;
        }
        assert(same(fpa::successor(x), std::nextafter(x, inf)) || (x == 0 && fpa::successor(x) == std::numeric_limits<T>::denorm_min()));
        assert(same(fpa::predecessor(x), std::nextafter(x, -inf)) || (x == 0 && fpa::predecessor(x) == -std::numeric_limits<T>::denorm_min()));
        if (std::isfinite(x) && x != 0)
        {
            assert(fpa::exponent(x) == std::ilogb(x));
            // ulp : l'écart entre |x| et son successeur, sauf aux puissances de deux (Goldberg : l'écart au-dessus).
            T const a = std::fabs(x);
            assert(same(fpa::ulp(x), fpa::successor(a) - a) || a == std::numeric_limits<T>::max());
        }
    }
}

int main()
{
    splitmix64 g{2026};
    for (int i = 0; i < 200000; ++i)
    {
        std::uint64_t const b = g();
        check<double, std::uint64_t>(std::bit_cast<double>(b));
        check<float, std::uint32_t>(std::bit_cast<float>(static_cast<std::uint32_t>(b)));
    }
    double const specials[] = {0.0, -0.0, 0x1p-1074, -0x1p-1074, 0x1p-1022, std::numeric_limits<double>::max(),
                               std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(), 1.0, -1.0};
    for (double x : specials)
        check<double, std::uint64_t>(x);
    assert(std::isnan(fpa::successor(std::nan(""))) && std::isnan(fpa::ulp(std::nan(""))));
    assert(fpa::ulp(-std::numeric_limits<double>::infinity()) == std::numeric_limits<double>::infinity());
    std::puts("floating_point_arithmetic.representation : OK");
}
