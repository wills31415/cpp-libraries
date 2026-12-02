// wsl::integer (design/interfaces.md, décisions 59, 60, 62 et 74) : arithmétique comparée aux
// entiers de 128 bits, grands nombres (puissances, écriture décimale aller-retour), division
// euclidienne, pgcd, conversions (arrondi correct vers double comparé à la conversion matérielle
// d'un entier de 64 bits), refus, et à la compilation.
#include <wsl/numbers/integer.hpp>

#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <format>
#include <limits>
#include <stdexcept>

using wsl::integer;

static_assert(integer(6) * 7 == 42 && integer(-5) + 3 == -2 && -integer(4) == -4);
static_assert(integer(2).pow(10) == 1024 && integer(0).pow(0) == 1);
static_assert(div_euclid(integer(-7), integer(2)) == -4 && rem_euclid(integer(-7), integer(2)) == 1);
static_assert(gcd(integer(12), integer(-18)) == 6 && gcd(integer(0), integer(0)) == 0);
static_assert(static_cast<double>(integer(2).pow(60) + 1) == 0x1p60);   // arrondi au pair
static_assert(integer(3) < integer(5) && integer(-3) > integer(-5) && integer(0).sign() == 0);

namespace
{
    __extension__ typedef __int128 int128;
    __extension__ typedef unsigned __int128 uint128;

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

    integer of(int128 v)
    {
        bool const negative = v < 0;
        uint128 const m = negative ? static_cast<uint128>(-(v + 1)) + 1 : static_cast<uint128>(v);
        integer r = integer(static_cast<std::uint64_t>(m >> 64)) * integer(2).pow(64) + integer(static_cast<std::uint64_t>(m));
        return negative ? -r : r;
    }
}

int main()
{
    splitmix64 g{74};
    for (int i = 0; i < 30000; ++i)
    {
        auto const a = static_cast<std::int64_t>(g()) >> (g() % 63), b = static_cast<std::int64_t>(g()) >> (g() % 63);
        integer const x(a), y(b);
        assert(x + y == of(int128{a} + b) && x - y == of(int128{a} - b) && x * y == of(int128{a} * b));
        assert((x < y) == (a < b) && (x == y) == (a == b));
        assert(static_cast<std::int64_t>(x) == a);
        assert(std::bit_cast<std::uint64_t>(static_cast<double>(x)) == std::bit_cast<std::uint64_t>(static_cast<double>(a)));
        assert(std::bit_cast<std::uint32_t>(static_cast<float>(x)) == std::bit_cast<std::uint32_t>(static_cast<float>(a)));
        if (b != 0)
        {
            integer const q = div_euclid(x, y), r = rem_euclid(x, y);
            assert(q * y + r == x && r >= 0 && r < abs(y));
        }
        integer const d = gcd(x, y);
        if (!(d == 0))
            assert(rem_euclid(x, d) == 0 && rem_euclid(y, d) == 0 && gcd(div_euclid(x, d), div_euclid(y, d)) == 1);
        assert(integer(std::format("{}", a)) == x && to_string(x) == std::to_string(a));
    }
    // Division euclidienne de grands nombres (algorithme D) : diviseurs de 1 à 8 mots, mots
    // pleins (corrections de l'estimation du quotient), q b + r = a et 0 ≤ r < |b|.
    for (int i = 0; i < 3000; ++i)
    {
        auto word = [&] {
            std::uint64_t const w = g();
            switch (g() % 4)
            {
            case 0: return ~std::uint64_t{0};
            case 1: return std::uint64_t{1} << 63;
            default: return w;
            }
        };
        integer a = 0, b = 0;
        int const na = 1 + static_cast<int>(g() % 12), nb = 1 + static_cast<int>(g() % 8);
        for (int k = 0; k < na; ++k)
            a = a * integer(2).pow(64) + integer(word());
        for (int k = 0; k < nb; ++k)
            b = b * integer(2).pow(64) + integer(word());
        if (b == 0)
            continue;
        if (g() % 2)
            a = -a;
        integer const q = div_euclid(a, b), r = rem_euclid(a, b);
        assert(q * b + r == a && r >= 0 && r < abs(b));
    }
    // Grands nombres : (a b) / b = a, écriture décimale aller-retour, 2^1024 déborde en double.
    integer const big = integer(3).pow(500), other = integer(7).pow(300) + 1;
    assert(div_euclid(big * other, other) == big && rem_euclid(big * other + 5, other) == 5);
    assert(integer(to_string(-big)) == -big && to_string(integer(10).pow(30)) == "1" + std::string(30, '0'));
    assert(static_cast<double>(integer(2).pow(1024)) == std::numeric_limits<double>::infinity());
    assert(static_cast<double>(integer(2).pow(1023) * 3) == std::numeric_limits<double>::infinity());
    assert(static_cast<double>(integer(10).pow(22)) == 1e22 && static_cast<double>(integer(10).pow(23)) == 1e23);
    // Conversions vérifiées (décision 69).
    assert(integer(-0x1p70) == -integer(2).pow(70) && integer(3.0) == 3 && integer(-0.0) == 0);
    bool refused = false;
    try { (void)integer(0.5); } catch (std::domain_error const&) { refused = true; }
    assert(refused);
    refused = false;
    try { (void)integer(std::numeric_limits<double>::infinity()); } catch (std::domain_error const&) { refused = true; }
    assert(refused);
    refused = false;
    try { (void)static_cast<std::int32_t>(integer(2).pow(31)); } catch (std::domain_error const&) { refused = true; }
    assert(refused && static_cast<std::int32_t>(-integer(2).pow(31)) == std::numeric_limits<std::int32_t>::min());
    refused = false;
    try { (void)div_euclid(integer(1), integer(0)); } catch (std::domain_error const&) { refused = true; }
    assert(refused);
    std::puts("numbers.integer : OK");
}
