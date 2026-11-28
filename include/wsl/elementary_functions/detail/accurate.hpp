#pragma once

// Voie précise de l'arrondi correct (méthode de Ziv, design/interfaces.md, décision 41), en
// virgule fixe multiprécision (floating_point_arithmetic/detail/fixed_point.hpp) : la valeur est
// encadrée par [v − E, v + E] avec une borne E rigoureuse ; si les deux bornes s'arrondissent
// pareil, c'est l'arrondi correct (l'arrondi est monotone et exp(x), x ≠ 0, n'est jamais un
// milieu : Lindemann) ; sinon la précision augmente (L = 2, 4, 6, 12, 16 mots, soit jusqu'à
// 1008 bits ; les pires cas connus de exp en demandent environ 120).
//
// exp(x) = 2^k exp(r), k = floor(x / ln 2), r = x − k ln 2 dans [0, ln 2) ; exp(r) par Taylor
// en r' = r / 2^8, puis 8 carrés. Bornes (en unités u = 2^-F, chaque opération tronquant d'au
// plus u) :
//   r :        x tronqué (u) + k ln2 (|k| ≤ 1100 fois ln 2 tronqué, ≤ 1100 u) + soustraction (0)
//              ≤ 1101 u ;
//   r' :       ≤ 1101 u / 256 + u ≤ 6 u ;
//   Taylor :   N termes (N ≤ F/8 + 2 ≤ 128 pour F ≤ 1008), deux troncatures par terme, reste
//              ≤ 2 u une fois le terme nul : ≤ (2N + 4) u ≤ 400 u ; plus exp'(r') ≤ 1,003 fois
//              l'erreur de r' : ≤ 7 u ; e₀ ≤ 407 u (valeur dans [1, 1,003]) ;
//   carrés :   erreur relative ρ_{i+1} ≤ 2 ρ_i + ρ_i² + u, d'où après 8 carrés
//              ρ ≤ 2^8 · 1,01 · 407 u + 2^9 u ≤ 2^17 u ; valeur < 2, donc E ≤ 2^18 u.
// La borne retenue est E = 2^19 u (marge d'un facteur 2).

#include <wsl/elementary_functions/detail/exponential_tables.hpp>
#include <wsl/floating_point_arithmetic/detail/fixed_point.hpp>

#include <bit>
#include <cstdint>

namespace wsl::inline WSL_DEFAULTS::elementary_functions::detail::accurate
{
    using namespace floating_point_arithmetic::detail;

    // 2^n exact, |n| <= 1000.
    constexpr double power_of_two_exact(int n) noexcept
    {
        return std::bit_cast<double>(static_cast<std::uint64_t>(n + 1023) << 52);
    }

    template <int L>
    constexpr fixed<L> ln2() noexcept
    {
        static_assert(L <= 16, "ln 2 n'est tabulé que sur 16 mots (1024 bits)");
        fixed<L> r;
        // ln 2 = Σ w_i 2^(-64(i+1)) ; W = ln2 · 2^F = ln2 · 2^(64L − 16) : décalage de 16 bits.
        for (int i = 0; i < L; ++i)
            r.w[i] = (i == 0 ? 0 : ln2_words[i - 1] << 48) | (ln2_words[i] >> 16);
        return r;
    }

    // exp(r) pour r dans [0, ln 2) (erreur de r comprise dans la borne ci-dessus).
    template <int L>
    constexpr fixed<L> exp_kernel(fixed<L> const& r) noexcept
    {
        constexpr int squarings = 8;
        fixed<L> const small = shift_right(r, squarings);
        fixed<L> term = from_integer<L>(1), sum = term;
        for (std::uint64_t n = 1; !term.is_zero(); ++n)
        {
            term = divide(multiply(term, small), n);
            sum = add(sum, term);
        }
        for (int i = 0; i < squarings; ++i)
            sum = multiply(sum, sum);
        return sum;
    }

    inline constexpr std::uint64_t error_units = std::uint64_t{1} << 19;

    // Résultat décidé (bits du double) ou non.
    struct decision
    {
        bool decided;
        std::uint64_t bits;
    };

    // v ± E arrondis au format ; décidé s'ils coïncident.
    template <binary_format Format, int L>
    constexpr decision decide(fixed<L> const& v, std::uint64_t error, int E) noexcept
    {
        fixed<L> const e = units<L>(error);
        fixed<L> low = subtract(v, e);
        if (low.negative)
            low = fixed<L>{};
        std::uint64_t const a = round_nearest<Format>(low, E);
        std::uint64_t const b = round_nearest<Format>(add(v, e), E);
        return {a == b, a};
    }

    // x = k ln 2 + r, k = floor(x / ln 2), r dans [0, ln 2).
    template <int L>
    constexpr fixed<L> reduce(double x, std::int64_t& k) noexcept
    {
        fixed<L> const X = from_double<L>(x), LN2 = ln2<L>();
        double const estimate = x * 1.4426950408889634;
        k = static_cast<std::int64_t>(estimate) - (estimate < 0 ? 1 : 0);
        for (;;)
        {
            fixed<L> kl = multiply(from_integer<L>(k < 0 ? -k : k), LN2);
            kl.negative = k < 0 && !kl.is_zero();
            fixed<L> const r = subtract(X, kl);
            if (r.negative)
                --k;
            else if (compare_magnitude(r, LN2) >= 0)
                ++k;
            else
                return r;
        }
    }

    // exp(x) au format, x fini dans le domaine où le résultat n'est ni +∞ certain ni 0 certain.
    template <binary_format Format, int L>
    constexpr decision exp_at(double x) noexcept
    {
        std::int64_t k = 0;
        fixed<L> const r = reduce<L>(x, k);
        return decide<Format>(exp_kernel(r), error_units, static_cast<int>(k));
    }

    // 2^x = 2^k 2^f, k = floor(x), f = x − k dans [0, 1) exact (tronqué à u), r = f ln 2.
    template <binary_format Format, int L>
    constexpr decision exp2_at(double x) noexcept
    {
        std::int64_t k = static_cast<std::int64_t>(x);              // vers zéro, |x| < 1100
        if (x < static_cast<double>(k))
            --k;
        fixed<L> const f = subtract(from_double<L>(x), from_integer<L>(k));
        return decide<Format>(exp_kernel(multiply(f, ln2<L>())), error_units, static_cast<int>(k));
    }

    // e^x − 1. |x| < 2^-4 : x · g(x), g(x) = Σ x^n/(n+1)!, en relatif ; sinon 2^k exp(r) − 1.
    template <binary_format Format, int L>
    constexpr decision expm1_at(double x) noexcept
    {
        bool const negative = x < 0;
        double const a = negative ? -x : x;
        if (a < 0x1p-4)
        {
            // g par Taylor (signe de x) : terme t_n = t_{n−1} x/(n+1), deux troncatures par
            // terme, au plus F/4 + 2 termes : erreur ≤ (F/2 + 8) u ≤ 800 u.
            fixed<L> const X = from_double<L>(x);
            fixed<L> term = from_integer<L>(1), g = term;
            for (std::uint64_t n = 1; !term.is_zero(); ++n)
            {
                term = divide(multiply(term, X), n + 1);
                g = add(g, term);
            }
            // a = m 2^q, M = m 2^-53 (exact) ; e^x − 1 = ± g · M · 2^(q + 53).
            std::uint64_t const b = std::bit_cast<std::uint64_t>(a);
            int const biased = static_cast<int>(b >> 52);
            std::uint64_t const m = biased == 0 ? (b & ((std::uint64_t{1} << 52) - 1)) : ((b & ((std::uint64_t{1} << 52) - 1)) | (std::uint64_t{1} << 52));
            int const q = (biased == 0 ? -1074 : biased - 1075);
            fixed<L> M;
            M.w[0] = m >> 5;                                        // m · 2^-53 · 2^F : bits 48 − 53 = −5
            if (L > 1)
                M.w[1] = m << 59;
            fixed<L> const p = multiply(g, M);                      // g < 1,04, M < 1 : erreur ≤ 801 u
            decision d = decide<Format>(p, 1024, q + 53);
            if (negative)
                d.bits |= std::uint64_t{1} << (Format.precision == 53 ? 63 : 31);
            return d;
        }
        std::int64_t k = 0;
        fixed<L> const y = exp_kernel(reduce<L>(x, k));
        if (!negative)
        {
            // (y − 2^-k) 2^k ; 2^-k exact tant que k < F, négligeable (< u) au-delà.
            fixed<L> const one = from_integer<L>(1);
            fixed<L> const d = k < fixed<L>::fraction_bits ? subtract(y, shift_right(one, static_cast<int>(k))) : y;
            return decide<Format>(d, error_units + 1, static_cast<int>(k));
        }
        // 1 − 2^k y, k < 0, valeur dans (0, 1) ; rendue négative.
        fixed<L> const d = subtract(from_integer<L>(1), shift_right(y, static_cast<int>(-k)));
        decision r = decide<Format>(d, error_units + 1, 0);
        r.bits |= std::uint64_t{1} << (Format.precision == 53 ? 63 : 31);
        return r;
    }

    // ---- Logarithmes -------------------------------------------------------------------
    //
    // 1 + x = 2^e m, m dans [0,68 ; 1,46) (e d'après fl(1 + x)), m en virgule fixe exacte à u près ;
    // log(1 + x) = e ln 2 + 2 atanh(s), s = (m − 1)/(m + 1), |s| < 0,19 : série de atanh,
    // termes s^(2n+1)/(2n+1), au plus F/4 termes à deux troncatures : erreur ≤ (F/2 + 4) u,
    // doublée, plus s (u) et e ln 2 (≤ 1076 u) : ≤ (F + 1090) u ≤ 2100 u (F ≤ 1008). Près de 0
    // (|1 + x − 1| < 2^-4 avec e = 0), en relatif : log(1 + t) = t h(t), h(t) = Σ (−t)^n/(n+1),
    // erreur de h ≤ (F/2 + 8) u. log2 et log10 : division par ln 2, ln 10 (u de plus, et
    // l'erreur divisée par 0,69 au plus).

    template <int L>
    constexpr fixed<L> ln10() noexcept
    {
        static_assert(L <= 16, "ln 10 n'est tabulé que sur 16 mots (1024 bits)");
        fixed<L> r = from_integer<L>(2);
        for (int i = 0; i < L; ++i)
            r.w[i] |= (i == 0 ? 0 : ln10_words[i - 1] << 48) | (ln10_words[i] >> 16);
        return r;
    }

    enum class log_base
    {
        e,
        two,
        ten
    };

    template <log_base Base, int L>
    constexpr fixed<L> to_base(fixed<L> const& v) noexcept
    {
        if constexpr (Base == log_base::two)
            return divide(v, ln2<L>());
        else if constexpr (Base == log_base::ten)
            return divide(v, ln10<L>());
        else
            return v;
    }

    // Mantisse m 2^-53 d'un double a > 0 en virgule fixe (exacte), et son exposant q : a = m 2^q.
    template <int L>
    constexpr fixed<L> normalized_mantissa(double a, int& q) noexcept
    {
        std::uint64_t const b = std::bit_cast<std::uint64_t>(a);
        int const biased = static_cast<int>(b >> 52);
        std::uint64_t const m = biased == 0 ? (b & ((std::uint64_t{1} << 52) - 1)) : ((b & ((std::uint64_t{1} << 52) - 1)) | (std::uint64_t{1} << 52));
        q = biased == 0 ? -1074 : biased - 1075;
        fixed<L> M;
        M.w[0] = m >> 5;
        if (L > 1)
            M.w[1] = m << 59;
        return M;
    }

    // Signe du résultat posé sur une décision.
    template <binary_format Format>
    constexpr decision with_sign(decision d, bool negative) noexcept
    {
        if (negative && d.bits != 0)
            d.bits |= std::uint64_t{1} << (Format.precision == 53 ? 63 : 31);
        return d;
    }

    // log_Base(1 + x), x > −1 fini, 1 + x ≠ 1 (one_plus : vrai pour log1p, faux si l'argument
    // est 1 + x = x0 lui-même, x0 > 0).
    // x 2^n exact (résultat normal), n quelconque : par pas de 2^±1000.
    constexpr double scale_exact(double x, int n) noexcept
    {
        while (n > 1000)
        {
            x *= power_of_two_exact(1000);
            n -= 1000;
        }
        while (n < -1000)
        {
            x *= power_of_two_exact(-1000);
            n += 1000;
        }
        return x * power_of_two_exact(n);
    }

    // log_Base(1 + x) (one_plus) ou log_Base(x), argument > 0 fini et ≠ 1.
    template <binary_format Format, log_base Base, int L>
    constexpr decision log_at(double x, bool one_plus) noexcept
    {
        if (one_plus && x <= -0.5)                                  // 1 + x exact (Sterbenz)
        {
            x = 1.0 + x;
            one_plus = false;
        }
        // e : 1 + x (ou x) = 2^e m, m dans [√2/2, √2) d'après le double fl(1 + x) ; m peut sortir
        // un peu de l'intervalle (arrondi de fl), sans effet sur les bornes.
        double whole = one_plus ? 1.0 + x : x;
        int bias = 0;
        if (whole < 0x1p-1022)                                      // sous-normal : · 2^64, exact
        {
            whole *= 0x1p64;
            bias = 64;
        }
        std::uint64_t const wb = std::bit_cast<std::uint64_t>(whole);
        int e = static_cast<int>(wb >> 52) - 1023 - bias;
        if ((wb & ((std::uint64_t{1} << 52) - 1)) > 0x6a09e667f3bcdull)   // mantisse > √2 : m/2
            ++e;
        fixed<L> m;
        if (one_plus)                                               // x > −0,5 : e >= −1
            m = add(from_double<L>(scale_exact(x, -e)), e >= 0 ? shift_right(from_integer<L>(1), e) : from_integer<L>(2));
        else
            m = from_double<L>(scale_exact(x, -e));                 // exact
        fixed<L> const one = from_integer<L>(1);
        fixed<L> const t = subtract(m, one);
        // Près de 0, en relatif (e = 0 et |t| < 2^-4) : t h(t), t exact en double.
        if (e == 0 && compare_magnitude(t, shift_right(one, 4)) < 0)
        {
            double const td = one_plus ? x : x - 1.0;               // exact (Sterbenz pour log)
            double const ta = td < 0 ? -td : td;
            fixed<L> const T = from_double<L>(td);
            fixed<L> power = one, h = one;
            for (std::uint64_t n = 1; !power.is_zero(); ++n)
            {
                power = multiply(power, T);
                power.negative = !power.negative && !power.is_zero();   // (−t)^n
                h = add(h, divide(power, n + 1));
            }
            int q = 0;
            fixed<L> const M = normalized_mantissa<L>(ta, q);
            fixed<L> const p = to_base<Base>(multiply(h, M));
            return with_sign<Format>(decide<Format>(p, 4096, q + 53), td < 0);
        }
        fixed<L> const s = divide(t, add(m, one));
        fixed<L> const s2 = multiply(s, s);
        fixed<L> power = s, sum = s;
        for (std::uint64_t n = 1; !power.is_zero(); ++n)
        {
            power = multiply(power, s2);
            sum = add(sum, divide(power, 2 * n + 1));
        }
        fixed<L> value = add(sum, sum);                             // log m
        if (e != 0)
        {
            fixed<L> el = multiply(from_integer<L>(e < 0 ? -e : e), ln2<L>());
            el.negative = e < 0;
            value = add(el, value);
        }
        value = to_base<Base>(value);
        bool const negative = value.negative;
        value.negative = false;
        return with_sign<Format>(decide<Format>(value, 8192, 0), negative);
    }

    template <binary_format Format, int L>
    constexpr decision log_e_at(double x) noexcept { return log_at<Format, log_base::e, L>(x, false); }
    template <binary_format Format, int L>
    constexpr decision log2_at(double x) noexcept { return log_at<Format, log_base::two, L>(x, false); }
    template <binary_format Format, int L>
    constexpr decision log10_at(double x) noexcept { return log_at<Format, log_base::ten, L>(x, false); }
    template <binary_format Format, int L>
    constexpr decision log1p_at(double x) noexcept { return log_at<Format, log_base::e, L>(x, true); }

    // Boucle de Ziv : précision doublée jusqu'à la décision.
#define WSL_EF_ZIV(name)                                                                                       \
    template <binary_format Format>                                                                            \
    constexpr std::uint64_t name(double x) noexcept                                                            \
    {                                                                                                          \
        if (auto const d = name##_at<Format, 2>(x); d.decided)                                                 \
            return d.bits;                                                                                     \
        if (auto const d = name##_at<Format, 4>(x); d.decided)                                                 \
            return d.bits;                                                                                     \
        if (auto const d = name##_at<Format, 6>(x); d.decided)                                                 \
            return d.bits;                                                                                     \
        if (auto const d = name##_at<Format, 12>(x); d.decided)                                                \
            return d.bits;                                                                                     \
        return name##_at<Format, 16>(x).bits;                                                                  \
    }
    WSL_EF_ZIV(exp)
    WSL_EF_ZIV(exp2)
    WSL_EF_ZIV(expm1)
    WSL_EF_ZIV(log_e)
    WSL_EF_ZIV(log2)
    WSL_EF_ZIV(log10)
    WSL_EF_ZIV(log1p)
#undef WSL_EF_ZIV
}
