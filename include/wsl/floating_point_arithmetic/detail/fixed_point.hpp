#pragma once

// Virgule fixe multiprécision, pour la voie précise de l'arrondi correct (méthode de Ziv,
// design/interfaces.md, décision 41).
//
// fixed<L> : L mots de 64 bits, w[0] le plus fort, un signe à part ; valeur
//     (−1)^negative · W · 2^-F,   W = Σ w[i] 2^(64(L−1−i)),   F = 64 L − 16 :
// 16 bits entiers (|valeur| < 2^15), F bits de fraction. Toutes les opérations tronquent
// vers zéro : chacune ajoute au plus 2^-F d'erreur absolue (une unité de W), ce que les bornes
// d'erreur des appelants comptent.
//
// round_nearest : arrondit au plus proche (milieu vers le haut) une valeur positive W·2^(E−F)
// dans un format binaire (double, float), sous-normaux, zéro et infini compris. Une valeur
// encadrée [inf, sup] est décidée quand les deux bornes s'arrondissent pareil : l'arrondi est
// monotone, et la vraie valeur n'est jamais un milieu (fonctions transcendantes).

#include <array>
#include <bit>
#include <cstdint>

namespace wsl::inline WSL_DEFAULTS::floating_point_arithmetic::detail
{
    __extension__ typedef unsigned __int128 uint128;

    template <int L>
    struct fixed
    {
        static constexpr int words = L;
        static constexpr int integer_bits = 16;
        static constexpr int fraction_bits = 64 * L - integer_bits;
        std::array<std::uint64_t, L> w{};
        bool negative = false;

        constexpr bool is_zero() const noexcept
        {
            for (auto v : w)
                if (v != 0)
                    return false;
            return true;
        }
    };

    // ---- module (magnitudes) ----------------------------------------------------------
    template <int L>
    constexpr int compare_magnitude(fixed<L> const& a, fixed<L> const& b) noexcept
    {
        for (int i = 0; i < L; ++i)
            if (a.w[i] != b.w[i])
                return a.w[i] < b.w[i] ? -1 : 1;
        return 0;
    }

    template <int L>
    constexpr fixed<L> add_magnitude(fixed<L> const& a, fixed<L> const& b) noexcept
    {
        fixed<L> r;
        std::uint64_t carry = 0;
        for (int i = L - 1; i >= 0; --i)
        {
            uint128 const s = uint128{a.w[i]} + b.w[i] + carry;
            r.w[i] = static_cast<std::uint64_t>(s);
            carry = static_cast<std::uint64_t>(s >> 64);
        }
        return r;
    }

    // a − b, |a| >= |b|.
    template <int L>
    constexpr fixed<L> subtract_magnitude(fixed<L> const& a, fixed<L> const& b) noexcept
    {
        fixed<L> r;
        std::uint64_t borrow = 0;
        for (int i = L - 1; i >= 0; --i)
        {
            uint128 const s = uint128{a.w[i]} - b.w[i] - borrow;
            r.w[i] = static_cast<std::uint64_t>(s);
            borrow = (s >> 64) != 0 ? 1 : 0;
        }
        return r;
    }

    // ---- avec signe -----------------------------------------------------------------
    template <int L>
    constexpr fixed<L> add(fixed<L> const& a, fixed<L> const& b) noexcept
    {
        if (a.negative == b.negative)
        {
            fixed<L> r = add_magnitude(a, b);
            r.negative = a.negative;
            return r;
        }
        bool const a_larger = compare_magnitude(a, b) >= 0;
        fixed<L> r = a_larger ? subtract_magnitude(a, b) : subtract_magnitude(b, a);
        r.negative = (a_larger ? a.negative : b.negative) && !r.is_zero();
        return r;
    }

    template <int L>
    constexpr fixed<L> subtract(fixed<L> const& a, fixed<L> b) noexcept
    {
        b.negative = !b.negative && !b.is_zero();
        return add(a, b);
    }

    // a · b, tronqué.
    template <int L>
    constexpr fixed<L> multiply(fixed<L> const& a, fixed<L> const& b) noexcept
    {
        std::array<std::uint64_t, 2 * L> p{};                       // p[0] le plus fort
        for (int i = L - 1; i >= 0; --i)
        {
            std::uint64_t carry = 0;
            for (int j = L - 1; j >= 0; --j)
            {
                uint128 const t = uint128{a.w[i]} * b.w[j] + p[i + j + 1] + carry;
                p[i + j + 1] = static_cast<std::uint64_t>(t);
                carry = static_cast<std::uint64_t>(t >> 64);
            }
            p[i] += carry;
        }
        // W = P · 2^-F : P décalé de F = 64 L − 16 bits, soit L mots moins 16 bits.
        fixed<L> r;
        for (int i = 0; i < L; ++i)
            r.w[i] = (p[i] << 16) | (p[i + 1] >> 48);
        r.negative = (a.negative != b.negative) && !r.is_zero();
        return r;
    }

    // a / d (d > 0, entier), tronqué.
    template <int L>
    constexpr fixed<L> divide(fixed<L> const& a, std::uint64_t d) noexcept
    {
        fixed<L> r;
        uint128 remainder = 0;
        for (int i = 0; i < L; ++i)
        {
            uint128 const t = (remainder << 64) | a.w[i];
            r.w[i] = static_cast<std::uint64_t>(t / d);
            remainder = t % d;
        }
        r.negative = a.negative && !r.is_zero();
        return r;
    }

    // a / b (b ≠ 0), tronqué : division longue, bit par bit (voie précise seulement).
    template <int L>
    constexpr fixed<L> divide(fixed<L> const& a, fixed<L> const& b) noexcept
    {
        // Q = floor(A · 2^F / B) : le reste parcourt les bits de A suivis de F zéros.
        constexpr int F = fixed<L>::fraction_bits;
        fixed<L> quotient;
        std::array<std::uint64_t, L + 1> r{};                       // reste sur L + 1 mots
        std::array<std::uint64_t, L + 1> d{};
        for (int i = 0; i < L; ++i)
            d[i + 1] = b.w[i];
        auto shift_in = [&](std::uint64_t bit) {
            for (int i = 0; i < L; ++i)
                r[i] = (r[i] << 1) | (r[i + 1] >> 63);
            r[L] = (r[L] << 1) | bit;
        };
        auto at_least = [&]() {
            for (int i = 0; i <= L; ++i)
                if (r[i] != d[i])
                    return r[i] > d[i];
            return true;
        };
        auto take = [&]() {
            std::uint64_t borrow = 0;
            for (int i = L; i >= 0; --i)
            {
                uint128 const t = uint128{r[i]} - d[i] - borrow;
                r[i] = static_cast<std::uint64_t>(t);
                borrow = (t >> 64) != 0 ? 1 : 0;
            }
        };
        int const total = 64 * L + F;                               // bits de A, puis F zéros
        for (int k = 0; k < total; ++k)
        {
            std::uint64_t bit = 0;
            if (k < 64 * L)
                bit = (a.w[k / 64] >> (63 - k % 64)) & 1;
            shift_in(bit);
            bool const one = at_least();
            if (one)
                take();
            int const position = total - 1 - k;                     // poids 2^position dans Q
            if (one && position < 64 * L)
                quotient.w[L - 1 - position / 64] |= std::uint64_t{1} << (position % 64);
        }
        quotient.negative = (a.negative != b.negative) && !quotient.is_zero();
        return quotient;
    }

    // a · 2^-s (s >= 0), tronqué.
    template <int L>
    constexpr fixed<L> shift_right(fixed<L> const& a, int s) noexcept
    {
        fixed<L> r;
        int const words = s / 64, bits = s % 64;
        for (int i = L - 1; i >= 0; --i)
        {
            int const source = i - words;
            if (source < 0)
                continue;
            std::uint64_t v = a.w[source] >> bits;
            if (bits != 0 && source > 0)
                v |= a.w[source - 1] << (64 - bits);
            r.w[i] = v;
        }
        r.negative = a.negative && !r.is_zero();
        return r;
    }

    // Une unité de W (2^-F) : le pas des bornes d'erreur.
    template <int L>
    constexpr fixed<L> units(std::uint64_t n) noexcept
    {
        fixed<L> r;
        r.w[L - 1] = n;
        return r;
    }

    // Entier n, |n| < 2^15.
    template <int L>
    constexpr fixed<L> from_integer(std::int64_t n) noexcept
    {
        fixed<L> r;
        std::uint64_t const m = n < 0 ? static_cast<std::uint64_t>(-n) : static_cast<std::uint64_t>(n);
        r.w[0] = m << 48;
        r.negative = n < 0;
        return r;
    }

    // x double fini, |x| < 2^15, tronqué à 2^-F.
    template <int L>
    constexpr fixed<L> from_double(double x) noexcept
    {
        fixed<L> r;
        std::uint64_t const b = std::bit_cast<std::uint64_t>(x);
        int const biased = static_cast<int>((b >> 52) & 0x7ff);
        std::uint64_t mantissa = b & ((std::uint64_t{1} << 52) - 1);
        int exponent = biased - 1075;                               // x = mantissa · 2^exponent
        if (biased == 0)
            exponent = -1074;
        else
            mantissa |= std::uint64_t{1} << 52;
        // W = mantissa · 2^(exponent + F) : le bit de poids 2^0 de mantissa va à la position
        // exponent + F, comptée depuis le bas de W.
        int const position = exponent + fixed<L>::fraction_bits;
        if (mantissa == 0 || position + 53 <= 0)
            return r;
        for (int bit = 0; bit < 53; ++bit)
        {
            if (((mantissa >> bit) & 1) == 0)
                continue;
            int const p = position + bit;
            if (p < 0)
                continue;
            r.w[L - 1 - p / 64] |= std::uint64_t{1} << (p % 64);
        }
        r.negative = (b >> 63) != 0;
        return r;
    }

    // Format binaire de destination.
    struct binary_format
    {
        int precision;                                              // bits de mantisse, implicite compris
        int min_exponent;                                           // plus petit exposant normal
        int max_exponent;
    };
    inline constexpr binary_format binary64{53, -1022, 1023};
    inline constexpr binary_format binary32{24, -126, 127};

    // W · 2^(E − F) (magnitude de a, a >= 0 attendu) arrondi au plus proche dans le format,
    // milieu vers le haut ; rendu comme les bits du nombre (signe non compris), ou l'infini.
    template <binary_format Format, int L>
    constexpr std::uint64_t round_nearest(fixed<L> const& a, int E) noexcept
    {
        constexpr int F = fixed<L>::fraction_bits;
        constexpr int mantissa_bits = Format.precision - 1;
        constexpr std::uint64_t infinity_bits = static_cast<std::uint64_t>(Format.max_exponent + Format.max_exponent + 1)
                                                << mantissa_bits;
        int length = 0;                                             // longueur en bits de W
        for (int i = 0; i < L; ++i)
            if (a.w[i] != 0)
            {
                length = 64 * (L - 1 - i) + (64 - std::countl_zero(a.w[i]));
                break;
            }
        if (length == 0)
            return 0;
        int const exponent = length - 1 + E - F;                   // floor(log2(valeur))
        int precision = Format.precision;
        if (exponent < Format.min_exponent)
            precision -= Format.min_exponent - exponent;
        int const shift = length - precision;                      // bits retirés
        std::uint64_t n = 0;
        if (shift <= 0)
            n = a.w[L - 1] << -shift;                               // W < 2^precision : exact
        else
        {
            // q = floor(W · 2^-(shift − 1)) : les bits gardés et le bit d'arrondi.
            fixed<L> const q = shift_right(a, shift - 1);
            n = (q.w[L - 1] + 1) >> 1;
        }
        // Sous-normal : n compte des unités 2^(min_exponent − mantissa_bits), et ses bits sont n
        // (n = 2^mantissa_bits, après retenue, est le plus petit normal).
        if (exponent < Format.min_exponent)
            return n;
        // Normal : n · 2^(exponent − mantissa_bits), n dans [2^mantissa_bits, 2^precision].
        if (n == (std::uint64_t{1} << Format.precision))            // retenue : binade suivante
            return exponent + 1 > Format.max_exponent ? infinity_bits
                                                      : static_cast<std::uint64_t>(exponent + 1 + Format.max_exponent)
                                                            << mantissa_bits;
        if (exponent > Format.max_exponent)
            return infinity_bits;
        return (static_cast<std::uint64_t>(exponent + Format.max_exponent) << mantissa_bits)
             | (n - (std::uint64_t{1} << mantissa_bits));
    }
}
