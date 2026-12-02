#pragma once

// Le moteur de wsl::real (design/interfaces.md, décisions 61 et 70) : l'arithmétique des boules
// à précision arbitraire, à la manière d'Arb. Une boule [c ± r] a un centre dyadique c = ±m·2^e
// (m grand entier) et un rayon r majoré (bound : 64 bits de mantisse, arrondi vers le haut, ou
// infini). Chaque opération rend une boule qui contient tous les résultats exacts des points des
// boules d'entrée : les centres sont arrondis à p bits, et l'erreur de cet arrondi s'ajoute au
// rayon. Interne : sa forme peut changer sans rupture.

#include <wsl/number/detail/magnitude.hpp>

#include <bit>
#include <compare>
#include <cstdint>
#include <limits>
#include <optional>
#include <utility>

namespace wsl::detail::reals
{
    using integers::big;
    __extension__ typedef unsigned __int128 uint128;

    // --- Majorants : m · 2^e, m < 2^64, arrondis vers le haut ; ou +∞ -------------------------

    struct bound
    {
        std::uint64_t m = 0;
        std::int64_t e = 0;
        bool infinite = false;

        static constexpr bound zero() { return {}; }
        static constexpr bound unbounded() { return {0, 0, true}; }
        static constexpr bound power_of_two(std::int64_t k) { return {1, k, false}; }

        constexpr bool is_zero() const { return !infinite && m == 0; }

        // Le plus petit k tel que la valeur ≤ 2^k (pour comparer à une précision demandée).
        constexpr std::int64_t log2_ceiling() const
        {
            if (infinite)
                return std::numeric_limits<std::int64_t>::max();
            if (m == 0)
                return std::numeric_limits<std::int64_t>::min();
            return e + std::bit_width(m - 1);                   // m ≤ 2^bit_width(m − 1)
        }
    };

    // Majorant de (v · 2^e), v sur 128 bits.
    constexpr bound bound_up(uint128 v, std::int64_t e)
    {
        if (v == 0)
            return {};
        int const width = 128 - (std::countl_zero(static_cast<std::uint64_t>(v >> 64)) + (v >> 64 == 0 ? std::countl_zero(static_cast<std::uint64_t>(v)) : 0));
        int const shift = width > 64 ? width - 64 : 0;
        uint128 m = v >> shift;
        if (shift > 0 && (v & ((uint128{1} << shift) - 1)) != 0)
            ++m;
        if (m >> 64)
        {
            m = (m >> 1) + (m & 1);
            return {static_cast<std::uint64_t>(m), e + shift + 1, false};
        }
        return {static_cast<std::uint64_t>(m), e + shift, false};
    }

    constexpr bound add_up(bound const& a, bound const& b)
    {
        if (a.infinite || b.infinite)
            return bound::unbounded();
        if (a.m == 0)
            return b;
        if (b.m == 0)
            return a;
        bound const& big_one = a.e >= b.e ? a : b;
        bound const& small = a.e >= b.e ? b : a;
        std::int64_t const d = big_one.e - small.e;
        // Aligné sur l'exposant de la plus petite, sur 128 bits si possible ; sinon la plus petite
        // devient une unité de la plus grande (majorant).
        if (d < 63)
        {
            uint128 const s = (uint128{big_one.m} << d) + small.m;
            return bound_up(s, small.e);
        }
        return bound_up(uint128{big_one.m} + 1, big_one.e);
    }

    constexpr bound mul_up(bound const& a, bound const& b)
    {
        if (a.infinite || b.infinite)
            return (a.is_zero() || b.is_zero()) ? bound::zero() : bound::unbounded();
        return bound_up(uint128{a.m} * b.m, a.e + b.e);
    }

    // Majorant de a / b, b > 0 (un minorant de b est attendu).
    constexpr bound div_up(bound const& a, bound const& b)
    {
        if (a.infinite || b.infinite || b.m == 0)
            return a.is_zero() ? bound::zero() : bound::unbounded();
        uint128 const q = ((uint128{a.m} << 64) + b.m - 1) / b.m;
        return bound_up(q, a.e - b.e - 64);
    }

    // --- Dyadiques exacts : ±m · 2^e -------------------------------------------------------------

    struct dyadic
    {
        bool negative = false;
        big m;
        std::int64_t e = 0;

        constexpr bool is_zero() const { return m.is_zero(); }
        // Exposant de tête : 2^top ≤ |x| < 2^(top+1).
        constexpr std::int64_t top() const { return e + m.bit_length() - 1; }

        friend constexpr dyadic operator-(dyadic x)
        {
            x.negative = !x.negative && !x.is_zero();
            return x;
        }
    };

    constexpr dyadic of_integer(bool negative, big m) { return {negative && !m.is_zero(), std::move(m), 0}; }

    constexpr dyadic of_double(double x)                       // x fini
    {
        if (x == 0)
            return {};
        std::uint64_t const b = std::bit_cast<std::uint64_t>(x);
        int const biased = static_cast<int>((b >> 52) & 0x7ff);
        std::uint64_t m = b & ((std::uint64_t{1} << 52) - 1);
        std::int64_t e = biased - 1075;
        if (biased == 0)
            e = -1074;
        else
            m |= std::uint64_t{1} << 52;
        return {x < 0, big(m), e};
    }

    // Majorant et minorant de |x|.
    constexpr bound magnitude_up(dyadic const& x)
    {
        if (x.is_zero())
            return {};
        int const L = x.m.bit_length();
        if (L <= 64)
            return {x.m.bits_at(0), x.e, false};
        std::uint64_t top = x.m.shifted_right(L - 64).bits_at(0);
        bool const rest = x.m.any_below(L - 64);
        return bound_up(uint128{top} + (rest ? 1 : 0), x.e + (L - 64));
    }
    constexpr bound magnitude_down(dyadic const& x)
    {
        if (x.is_zero())
            return {};
        int const L = x.m.bit_length();
        if (L <= 64)
            return {x.m.bits_at(0), x.e, false};
        return {x.m.shifted_right(L - 64).bits_at(0), x.e + (L - 64), false};
    }

    constexpr dyadic add(dyadic const& a, dyadic const& b)
    {
        if (a.is_zero())
            return b;
        if (b.is_zero())
            return a;
        std::int64_t const e = a.e < b.e ? a.e : b.e;
        big const am = a.m.shifted_left(static_cast<int>(a.e - e)), bm = b.m.shifted_left(static_cast<int>(b.e - e));
        if (a.negative == b.negative)
            return {a.negative, am + bm, e};
        if (!(am < bm))
            return {a.negative && !(am == bm), am - bm, e};
        return {b.negative, bm - am, e};
    }
    constexpr dyadic mul(dyadic const& a, dyadic const& b)
    {
        if (a.is_zero() || b.is_zero())
            return {};
        return {a.negative != b.negative, a.m * b.m, a.e + b.e};
    }

    constexpr std::strong_ordering compare(dyadic const& a, dyadic const& b)
    {
        dyadic const d = add(a, -b);
        if (d.is_zero())
            return std::strong_ordering::equal;
        return d.negative ? std::strong_ordering::less : std::strong_ordering::greater;
    }

    // Arrondi au plus proche sur p bits ; l'erreur commise est majorée par error (une demi-unité,
    // majorée par une unité du dernier bit gardé).
    struct rounded
    {
        dyadic value;
        bound error;
    };
    constexpr rounded round(dyadic const& x, int p)
    {
        int const L = x.m.bit_length();
        if (L <= p)
            return {x, {}};
        int const drop = L - p;
        big kept = x.m.shifted_right(drop);
        bool const up = x.m.bit(drop - 1);
        if (up)
            kept = kept + big(1);
        return {{x.negative, std::move(kept), x.e + drop}, bound::power_of_two(x.e + drop)};
    }

    // q = n / d à p bits (d ≠ 0), et un majorant de l'erreur.
    constexpr rounded divide(dyadic const& n, dyadic const& d, int p)
    {
        if (n.is_zero())
            return {{}, {}};
        int const shift = p + 2 + d.m.bit_length() - n.m.bit_length();
        big const num = shift > 0 ? n.m.shifted_left(shift) : n.m;
        auto const [q, r] = integers::divide(num, d.m);
        std::int64_t const e = n.e - d.e - (shift > 0 ? shift : 0);
        dyadic const value{n.negative != d.negative, q, e};
        auto rr = round(value, p);
        rr.error = add_up(rr.error, r.is_zero() ? bound::zero() : bound::power_of_two(e));
        return rr;
    }

    // ⌊√x⌋ sur p bits (x ≥ 0), et un majorant de l'erreur.
    constexpr big isqrt(big const& n)
    {
        if (n.is_zero())
            return n;
        // Newton entier, depuis un majorant : x ← ⌊(x + n/x)/2⌋ décroît jusqu'à ⌊√n⌋.
        big x = big(1).shifted_left((n.bit_length() + 1) / 2 + 1);
        for (;;)
        {
            big const y = (x + integers::divide(n, x).quotient).shifted_right(1);
            if (!(y < x))
                return x;
            x = y;
        }
    }
    constexpr rounded sqrt(dyadic const& x, int p)
    {
        if (x.is_zero())
            return {{}, {}};
        // √(m 2^e) = √(m 2^(e − 2s)) · 2^s avec e − 2s pair… : m décalé pour 2p + 2 bits de racine.
        std::int64_t shift = 2 * static_cast<std::int64_t>(p + 2) - x.m.bit_length();
        if (shift < 0)
            shift = 0;
        if ((x.e - shift) % 2 != 0)
            ++shift;
        big const r = isqrt(x.m.shifted_left(static_cast<int>(shift)));
        dyadic const value{false, r, (x.e - shift) / 2};
        auto rr = round(value, p);
        rr.error = add_up(rr.error, bound::power_of_two(value.e));
        return rr;
    }

    // --- Boules ------------------------------------------------------------------------------------

    struct ball
    {
        dyadic center;
        bound radius;

        static constexpr ball exact(dyadic c) { return {std::move(c), {}}; }
        static constexpr ball unbounded() { return {{}, bound::unbounded()}; }
    };

    constexpr ball operator-(ball b)
    {
        b.center = -b.center;
        return b;
    }
    constexpr ball add(ball const& a, ball const& b, int p)
    {
        auto [c, err] = round(add(a.center, b.center), p);
        return {std::move(c), add_up(add_up(a.radius, b.radius), err)};
    }
    constexpr ball mul(ball const& a, ball const& b, int p)
    {
        auto [c, err] = round(mul(a.center, b.center), p);
        bound r = add_up(mul_up(magnitude_up(a.center), b.radius), mul_up(magnitude_up(b.center), a.radius));
        r = add_up(add_up(r, mul_up(a.radius, b.radius)), err);
        return {std::move(c), r};
    }
    constexpr dyadic to_dyadic(bound const& r) { return {false, big(r.m), r.e}; }

    // a / b : sans borne si b peut contenir 0 à cette précision.
    constexpr ball div(ball const& a, ball const& b, int p)
    {
        if (a.radius.infinite || b.radius.infinite || b.center.is_zero())
            return ball::unbounded();
        dyadic const modulus{false, b.center.m, b.center.e};          // |c_b|
        dyadic const gap = add(modulus, -to_dyadic(b.radius));        // |c_b| − r_b, exact
        if (gap.negative || gap.is_zero())
            return ball::unbounded();
        auto [c, err] = divide(a.center, b.center, p);
        // |x/y − c_a/c_b| ≤ (|c_a| r_b + |c_b| r_a) / (|c_b| (|c_b| − r_b)) : deux divisions par des minorants.
        bound const num = add_up(mul_up(magnitude_up(a.center), b.radius), mul_up(magnitude_up(b.center), a.radius));
        bound const r = num.is_zero() ? bound::zero() : div_up(div_up(num, magnitude_down(b.center)), magnitude_down(gap));
        return {std::move(c), add_up(r, err)};
    }

    // √a : une boule à cheval sur 0 donne la boule [0, √(c + r)] ; entièrement négative : nullopt
    // (hors du domaine).
    constexpr std::optional<ball> sqrt(ball const& a, int p)
    {
        if (a.radius.infinite)
            return ball::unbounded();
        dyadic const r = to_dyadic(a.radius);
        dyadic const low = add(a.center, -r), high = add(a.center, r);
        if (high.negative)
            return std::nullopt;
        if (low.negative || low.is_zero())
        {
            // [0, U], U ≥ √high : centre U/2, rayon U/2.
            auto const [s, err] = sqrt(high, p);
            bound const upper = add_up(magnitude_up(s), err);
            if (upper.is_zero())
                return ball::exact({});
            bound const half{upper.m, upper.e - 1, false};
            return ball{to_dyadic(half), half};
        }
        auto [s, err] = sqrt(a.center, p);
        if (a.radius.is_zero())
            return ball{std::move(s), err};
        // |√x − √c| ≤ r / (√(c − r) + √c) ≤ r / √(c − r) ; √(c − r) minoré à 64 bits.
        auto const [root, root_err] = sqrt(low, 64);
        dyadic const root_low = add(root, -to_dyadic(root_err));
        if (root_low.negative || root_low.is_zero())
            return ball::unbounded();
        return ball{std::move(s), add_up(div_up(a.radius, magnitude_down(root_low)), err)};
    }
}
