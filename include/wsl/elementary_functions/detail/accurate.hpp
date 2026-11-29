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
#include <wsl/elementary_functions/detail/trigonometric_tables.hpp>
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

    // v ± e arrondis au format ; décidé s'ils coïncident (e : borne en virgule fixe).
    template <binary_format Format, int L>
    constexpr decision decide_by(fixed<L> const& v, fixed<L> const& e, int E) noexcept
    {
        fixed<L> low = subtract(v, e);
        if (low.negative)
            low = fixed<L>{};
        std::uint64_t const a = round_nearest<Format>(low, E);
        std::uint64_t const b = round_nearest<Format>(add(v, e), E);
        return {a == b, a};
    }

    // v ± error unités (2^-F).
    template <binary_format Format, int L>
    constexpr decision decide(fixed<L> const& v, std::uint64_t error, int E) noexcept
    {
        return decide_by<Format>(v, units<L>(error), E);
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
        std::uint64_t m = biased == 0 ? (b & ((std::uint64_t{1} << 52) - 1)) : ((b & ((std::uint64_t{1} << 52) - 1)) | (std::uint64_t{1} << 52));
        q = biased == 0 ? -1074 : biased - 1075;
        if (biased == 0)                                            // sous-normal : M dans [1/2, 1)
        {
            int const lead = std::countl_zero(m) - 11;
            m <<= lead;
            q -= lead;
        }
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

    // ---- pow -----------------------------------------------------------------------------
    //
    // x^y = exp(a), a = y log x, x > 0 fini ≠ 1, y fini (|y| >= 2^-64), |a| <= 746 (l'appelant
    // rend 0 ou ∞ au-delà). log x = V 2^G, V >= 0 (signe à part), par les deux voies de log_at :
    // près de 1 (e = 0, |t| < 2^-4), V = h(t) M en relatif (t = M 2^G), erreur ≤ 513 u ; sinon
    // V = |log x|, G = 0, erreur ≤ 2100 u. a = (M_y V) 2^T, T = q_y + 53 + G, M_y la mantisse de y
    // (exacte) : |M_y V| >= 2^-5,1 et |a| < 2^9,6, donc T ≤ 14 ; décalage à gauche : erreur
    // multipliée par 2^T ; à droite : une unité de plus. exp(a) = 2^k exp(r), r = a − k ln 2,
    // erreur de r ≤ e_a + 1101 u ; exp_kernel : erreur relative ≤ 1,01 e_r + 2^18 u, valeur < 2 :
    // E ≤ 3 e_r + 2^19 u.

    // a · 2^s, 0 <= s < 64, |a 2^s| < 2^15 : exact.
    template <int L>
    constexpr fixed<L> shift_left(fixed<L> const& a, int s) noexcept
    {
        if (s == 0)
            return a;
        fixed<L> r;
        for (int i = 0; i < L; ++i)
            r.w[i] = (a.w[i] << s) | (i + 1 < L ? a.w[i + 1] >> (64 - s) : 0);
        r.negative = a.negative;
        return r;
    }

    // Valeur approchée (double) d'un nombre en virgule fixe, |a| < 2^15.
    template <int L>
    constexpr double approximate(fixed<L> const& a) noexcept
    {
        double r = 0;
        for (int i = 0; i < 2 && i < L; ++i)
            r += static_cast<double>(a.w[i]) * (i == 0 ? 0x1p-48 : 0x1p-112);
        return a.negative ? -r : r;
    }

    template <binary_format Format, int L>
    constexpr decision pow_at(double x, double y) noexcept
    {
        // log x, comme log_at (argument x lui-même).
        double whole = x;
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
        fixed<L> const m = from_double<L>(scale_exact(x, -e));     // exact
        fixed<L> const one = from_integer<L>(1);
        fixed<L> const t = subtract(m, one);
        fixed<L> V;
        int G = 0;
        std::uint64_t error_v = 0;
        bool log_negative = false;
        if (e == 0 && compare_magnitude(t, shift_right(one, 4)) < 0)
        {
            double const td = x - 1.0;                              // exact (Sterbenz)
            fixed<L> const T = from_double<L>(td);
            fixed<L> power = one, h = one;
            for (std::uint64_t n = 1; !power.is_zero(); ++n)
            {
                power = multiply(power, T);
                power.negative = !power.negative && !power.is_zero();   // (−t)^n
                h = add(h, divide(power, n + 1));
            }
            int q = 0;
            fixed<L> const M = normalized_mantissa<L>(td < 0 ? -td : td, q);
            V = multiply(h, M);
            G = q + 53;
            error_v = 513;
            log_negative = td < 0;
        }
        else
        {
            fixed<L> const s = divide(t, add(m, one));
            fixed<L> const s2 = multiply(s, s);
            fixed<L> power = s, sum = s;
            for (std::uint64_t n = 1; !power.is_zero(); ++n)
            {
                power = multiply(power, s2);
                sum = add(sum, divide(power, 2 * n + 1));
            }
            fixed<L> value = add(sum, sum);
            if (e != 0)
            {
                fixed<L> el = multiply(from_integer<L>(e < 0 ? -e : e), ln2<L>());
                el.negative = e < 0;
                value = add(el, value);
            }
            log_negative = value.negative;
            value.negative = false;
            V = value;
            error_v = 2100;
        }

        // a = y log x.
        int qy = 0;
        fixed<L> P = multiply(normalized_mantissa<L>(y < 0 ? -y : y, qy), V);
        int const T = qy + 53 + G;
        std::uint64_t error_a = 0;
        if (T >= 0)
        {
            P = shift_left(P, T);
            error_a = (error_v + 1) << T;
        }
        else
        {
            P = -T < fixed<L>::fraction_bits ? shift_right(P, -T) : fixed<L>{};
            error_a = error_v + 2;
        }
        P.negative = (log_negative != (y < 0)) && !P.is_zero();

        // exp(a) = 2^k exp(r), k = floor(a / ln 2).
        fixed<L> const LN2 = ln2<L>();
        double const estimate = approximate(P) * 1.4426950408889634;
        std::int64_t k = static_cast<std::int64_t>(estimate) - (estimate < 0 ? 1 : 0);
        fixed<L> r;
        for (;;)
        {
            fixed<L> kl = multiply(from_integer<L>(k < 0 ? -k : k), LN2);
            kl.negative = k < 0 && !kl.is_zero();
            r = subtract(P, kl);
            if (r.negative)
                --k;
            else if (compare_magnitude(r, LN2) >= 0)
                ++k;
            else
                break;
        }
        return decide<Format>(exp_kernel(r), 3 * (error_a + 1101) + error_units, static_cast<int>(k));
    }

    // x^y exactement au milieu de deux flottants du format (x > 0 fini, y fini) ? Alors decided et
    // les bits du voisin pair (arrondi au pair). Seuls cas où la boucle de Ziv ne s'arrêterait pas.
    // x = m 2^e, y = Y 2^s (m, Y impairs) : x^y dyadique de mantisse impaire M ⇒ y > 0, m > 1 ;
    // pour s < 0, m doit être une puissance 2^-s-ième, donc m^(2^-s) < 2^53 avec m >= 3 : s >= −5 ;
    // M = m^y < 2^(p + 1) avec m >= 3 : y ≤ 35. Milieu : M 2^f, f un cran sous l'ulp de la valeur.
    template <binary_format Format>
    constexpr decision pow_midpoint(double x, double y) noexcept
    {
        if (!(y > 0) || y > 35)
            return {false, 0};
        auto odd_part = [](double v, int& exponent) {               // v = odd 2^exponent, v > 0
            std::uint64_t const b = std::bit_cast<std::uint64_t>(v);
            int const biased = static_cast<int>(b >> 52);
            std::uint64_t m = biased == 0 ? (b & ((std::uint64_t{1} << 52) - 1)) : ((b & ((std::uint64_t{1} << 52) - 1)) | (std::uint64_t{1} << 52));
            exponent = biased == 0 ? -1074 : biased - 1075;
            int const zeros = std::countr_zero(m);
            exponent += zeros;
            return m >> zeros;
        };
        int s = 0, e = 0;
        std::uint64_t const Y = odd_part(y, s);
        std::uint64_t m = odd_part(x, e);
        if (s < -5 || m == 1)
            return {false, 0};
        for (int i = 0; i < -s; ++i)                                // racine 2^-s-ième, exacte ou rien
        {
            if (e % 2 != 0)
                return {false, 0};
            std::uint64_t r = m, next = (m + 1) / 2;                // racine entière (Newton)
            while (next < r)
            {
                r = next;
                next = (r + m / r) / 2;
            }
            if (r * r != m)
                return {false, 0};
            m = r;
            e /= 2;
        }
        std::uint64_t const n = s > 0 ? Y << s : Y;                 // exposant entier, ≤ 35
        constexpr uint128 limit = uint128{1} << (Format.precision + 1);
        uint128 M = 1;
        for (std::uint64_t i = 0; i < n; ++i)
        {
            M *= m;
            if (M >= limit)
                return {false, 0};
        }
        int const f = e * static_cast<int>(n);
        int const width = 64 - std::countl_zero(static_cast<std::uint64_t>(M));   // M < 2^(p + 1)
        int const top = f + width - 1;                              // 2^top <= M 2^f < 2^(top+1)
        int const unit = top - (Format.precision - 1) > Format.min_exponent - (Format.precision - 1)
                       ? top - (Format.precision - 1) : Format.min_exponent - (Format.precision - 1);
        if (f != unit - 1)
            return {false, 0};
        // Voisins K 2^(f+1), K = (M ± 1)/2 : le pair.
        auto const low = static_cast<std::uint64_t>((M - 1) / 2);
        std::uint64_t const K = low % 2 == 0 ? low : low + 1;
        // K 2^(f+1) au format, par l'arrondi (exact ici) de la virgule fixe : K < 2^(p+1) <= 2^54.
        fixed<2> V;
        V.w[0] = K >> 6;                                            // K 2^-54 : bits 48 − 54 = −6
        V.w[1] = K << 58;
        return {true, round_nearest<Format>(V, f + 1 + 54)};
    }

    // ---- Trigonométrie ------------------------------------------------------------------
    //
    // x > 0 : y = x · 2/π modulo 4 par une fenêtre des bits de 2/π (table de 2560 bits : les bits
    // de poids >= 4 ne changent pas le quadrant, ceux au-delà de la fenêtre pèsent moins de
    // 2^-(F+7)) ; k = round(y), r = (y − k) π/2, |r| <= π/4 ; erreur de r ≤ 4 u. sin r et cos r par
    // Taylor (termes t_{n+1} = −t_n r²/((2n+2)(2n+3)), deux troncatures par terme, au plus F/3
    // termes) : ≤ (F + 16) u. Près de 0 (|x| < 2^-4), en relatif : x · Σ (−x²)^n/(2n+1)!. Les
    // valeurs minuscules près des zéros (x proche de k π/2) sont décidées en montant en
    // précision (la borne absolue y est grande devant la valeur).

    template <int L>
    constexpr fixed<L> half_pi() noexcept
    {
        static_assert(L <= 16, "π/2 n'est tabulé que sur 16 mots (1024 bits)");
        fixed<L> r = from_integer<L>(1);
        for (int i = 0; i < L; ++i)
            r.w[i] |= (i == 0 ? 0 : half_pi_words[i - 1] << 48) | (half_pi_words[i] >> 16);
        return r;
    }

    // x · 2/π modulo 4, x > 0 fini, en virgule fixe (dans [0, 4)).
    template <int L>
    constexpr fixed<L> times_two_over_pi(double x) noexcept
    {
        constexpr int F = fixed<L>::fraction_bits;
        std::uint64_t const b = std::bit_cast<std::uint64_t>(x);
        int const biased = static_cast<int>(b >> 52);
        std::uint64_t const m = biased == 0 ? (b & ((std::uint64_t{1} << 52) - 1)) : ((b & ((std::uint64_t{1} << 52) - 1)) | (std::uint64_t{1} << 52));
        int const q = biased == 0 ? -1074 : biased - 1075;          // x = m 2^q
        // Bits de 2/π de rang i (2/π = Σ b_i 2^-i, i >= 1) ; produit m · b_i 2^(q − i) ; on garde
        // i dans [first, last] : first = max(1, q − 1) (en deçà : multiples de 4), last = q + F + 60.
        int const first = q - 1 > 1 ? q - 1 : 1;
        int const last = q + F + 60;
        // Fenêtre W = Σ_{i=first..last} b_i 2^(last − i), entière, en mots (fort d'abord).
        constexpr int window_words = (64 * L + 128) / 64 + 2;
        std::array<std::uint64_t, window_words> w{};
        auto bit_of = [](int i) -> std::uint64_t {                  // b_i, 0 au-delà de la table
            if (i < 1 || i > 64 * 40)
                return 0;
            return (two_over_pi_words[(i - 1) / 64] >> (63 - (i - 1) % 64)) & 1;
        };
        for (int i = first; i <= last; ++i)
        {
            int const position = last - i;                          // poids 2^position dans W
            if (position >= 64 * window_words)
                continue;
            if (bit_of(i))
                w[window_words - 1 - position / 64] |= std::uint64_t{1} << (position % 64);
        }
        // P = m · W, puis y = P · 2^(q − last) ; on garde F bits de fraction et 2 bits entiers :
        // y mod 4 = (P >> (last − q − F)) mod 2^(F + 2), soit un décalage de F + 60 − F = 60 bits.
        std::array<std::uint64_t, window_words + 1> p{};
        std::uint64_t carry = 0;
        for (int i = window_words - 1; i >= 0; --i)
        {
            uint128 const t = uint128{w[i]} * m + carry;
            p[i + 1] = static_cast<std::uint64_t>(t);
            carry = static_cast<std::uint64_t>(t >> 64);
        }
        p[0] = carry;
        int const drop = last - q - F;                              // = 60
        fixed<L> y;
        // y.W = (P >> drop) mod 2^(F + 2) : les L mots de poids faible de P >> drop.
        for (int i = 0; i < L; ++i)
        {
            int const source_bit = drop + 64 * (L - 1 - i);         // bit de P au bas du mot i de y
            int const word = window_words - source_bit / 64;        // indice dans p (fort d'abord)
            int const shift = source_bit % 64;
            std::uint64_t v = word >= 0 && word <= window_words ? p[word] >> shift : 0;
            if (shift != 0 && word - 1 >= 0)
                v |= p[word - 1] << (64 - shift);
            y.w[i] = v;
        }
        y.w[0] &= (std::uint64_t{1} << (64 - fixed<L>::integer_bits + 2)) - 1;   // modulo 4
        return y;
    }

    // r et le quadrant : x = k π/2 + r, |r| <= π/4.
    template <int L>
    constexpr fixed<L> reduce_trig(double x, int& quadrant) noexcept
    {
        fixed<L> y = times_two_over_pi<L>(x);
        // k = round(y) : partie entière (2 bits) plus le premier bit de fraction.
        std::uint64_t const top = y.w[0] >> (64 - fixed<L>::integer_bits);   // partie entière, < 4
        std::uint64_t const half = (y.w[0] >> (64 - fixed<L>::integer_bits - 1)) & 1;
        quadrant = static_cast<int>((top + half) & 3);
        fixed<L> const k = from_integer<L>(static_cast<std::int64_t>(top + half));
        return multiply(subtract(y, k), half_pi<L>());
    }

    // sin r et cos r, |r| <= π/4 + ε.
    template <int L>
    constexpr void sin_cos_series(fixed<L> const& r, fixed<L>& sine, fixed<L>& cosine, bool want_sin, bool want_cos) noexcept
    {
        fixed<L> const r2 = multiply(r, r);
        if (want_sin)
        {
            fixed<L> term = r, sum = r;
            for (std::uint64_t n = 1; !term.is_zero(); ++n)
            {
                term = divide(multiply(term, r2), (2 * n) * (2 * n + 1));
                term.negative = !term.negative && !term.is_zero();
                sum = add(sum, term);
            }
            sine = sum;
        }
        if (want_cos)
        {
            fixed<L> term = from_integer<L>(1), sum = term;
            for (std::uint64_t n = 1; !term.is_zero(); ++n)
            {
                term = divide(multiply(term, r2), (2 * n - 1) * (2 * n));
                term.negative = !term.negative && !term.is_zero();
                sum = add(sum, term);
            }
            cosine = sum;
        }
    }

    enum class trig_function
    {
        sine,
        cosine,
        tangent
    };

    // q / d en virgule fixe, d > 0 éventuellement minuscule : d est d'abord ramené dans [1/2, 1)
    // (décalage exact), le quotient rendu avec son exposant ; erreur relative du quotient
    // ≤ e_q / q + e_d / d + 2 u (bornes absolues e_q, e_d en unités).
    template <binary_format Format, int L>
    constexpr decision decide_quotient(fixed<L> q, fixed<L> d, std::uint64_t error) noexcept
    {
        bool const negative = q.negative != d.negative;
        q.negative = d.negative = false;
        int shift = 0;                                              // d · 2^shift dans [1/2, 1)
        fixed<L> const half = shift_right(from_integer<L>(1), 1);
        while (compare_magnitude(d, half) < 0 && shift < fixed<L>::fraction_bits)
        {
            d = add(d, d);
            ++shift;
        }
        // Borne : |e_Q| ≤ (e_d 2^shift / d' + e_q / q) Q + 2 u, e = error u ; majorée en double
        // (valeurs approchées par défaut sur deux mots, marge de 1 %), puis en virgule fixe.
        auto approx = [](fixed<L> const& v) {
            double r = 0;
            for (int i = 0; i < 2 && i < L; ++i)
                r += static_cast<double>(v.w[i]) * (i == 0 ? 0x1p-48 : 0x1p-112);
            return r;
        };
        double const dv = approx(d), qv = approx(q);
        if (dv <= 0 || qv <= 0)
            return {false, 0};
        fixed<L> const quotient = divide(q, d);
        double const bound_units = static_cast<double>(error) * (scale_exact(1.0, shift) / dv + 1.0 / qv)
                                 * (approx(quotient) + 0x1p-40) * 1.01 + 4.0;
        if (!(bound_units < 0x1p900))
            return {false, 0};
        fixed<L> const e = add(from_double<L>(scale_exact(bound_units, -fixed<L>::fraction_bits)), units<L>(4));
        return with_sign<Format>(decide_by<Format>(quotient, e, shift), negative);
    }

    template <binary_format Format, trig_function Function, int L>
    constexpr decision trig_at(double x) noexcept
    {
        bool const x_negative = x < 0;
        double const a = x_negative ? -x : x;
        constexpr std::uint64_t error = 8192;
        if (a < 0x1p-4 && Function != trig_function::cosine)
        {
            // En relatif : sin a = a Σ (−a²)^n/(2n+1)! ; tan a = sin a / cos a.
            fixed<L> const A = from_double<L>(a);
            fixed<L> s, c;
            sin_cos_series(A, s, c, false, Function == trig_function::tangent);
            fixed<L> const a2 = multiply(A, A);
            fixed<L> term = from_integer<L>(1), h = term;
            for (std::uint64_t n = 1; !term.is_zero(); ++n)
            {
                term = divide(multiply(term, a2), (2 * n) * (2 * n + 1));
                term.negative = !term.negative && !term.is_zero();
                h = add(h, term);
            }
            int q = 0;
            fixed<L> const M = normalized_mantissa<L>(a, q);
            fixed<L> value = multiply(h, M);                        // sin a / 2^(q+53)
            if constexpr (Function == trig_function::tangent)
                value = divide(value, c);
            return with_sign<Format>(decide<Format>(value, error, q + 53), x_negative);
        }
        int quadrant = 0;
        fixed<L> const r = a <= 0x1.921fb54442d18p-1 ? from_double<L>(a) : reduce_trig<L>(a, quadrant);
        fixed<L> s, c;
        bool const odd = (quadrant & 1) != 0;
        if constexpr (Function == trig_function::tangent)
        {
            sin_cos_series(r, s, c, true, true);
            // tan = s/c (k pair) ou −c/s (k impair).
            decision d = odd ? decide_quotient<Format>(c, s, error) : decide_quotient<Format>(s, c, error);
            bool const flip = odd != x_negative;
            if (flip && d.bits != 0)
                d.bits ^= std::uint64_t{1} << (Format.precision == 53 ? 63 : 31);
            return d;
        }
        else
        {
            bool const use_sin = (Function == trig_function::sine) != odd;
            sin_cos_series(r, s, c, use_sin, !use_sin);
            fixed<L> v = use_sin ? s : c;
            // Signe : sin(kπ/2 + r) = sin r, cos r, −sin r, −cos r ; cos : cos r, −sin r, −cos r, sin r.
            bool negative = Function == trig_function::sine ? (quadrant >= 2) : (quadrant == 1 || quadrant == 2);
            if (Function == trig_function::sine && x_negative)
                negative = !negative;
            if (v.negative)
            {
                negative = !negative;
                v.negative = false;
            }
            return with_sign<Format>(decide<Format>(v, error, 0), negative);
        }
    }

    template <binary_format Format, int L>
    constexpr decision sin_at(double x) noexcept { return trig_at<Format, trig_function::sine, L>(x); }
    template <binary_format Format, int L>
    constexpr decision cos_at(double x) noexcept { return trig_at<Format, trig_function::cosine, L>(x); }
    template <binary_format Format, int L>
    constexpr decision tan_at(double x) noexcept { return trig_at<Format, trig_function::tangent, L>(x); }

    // ---- atan, atan2 ----------------------------------------------------------------------
    //
    // atan(z), z > 0 en virgule fixe : z > 1 → π/2 − atan(1/z) ; t > tan(π/8) → π/4 + atan((t − 1)/(t + 1)),
    // |u| < 0,18 ; série Σ (−1)^n u^(2n+1)/(2n+1), deux troncatures par terme, au plus F/5 termes :
    // erreur ≤ (2F/5 + 10) u. Petits rapports en relatif : atan z = z Σ (−z²)^n/(2n+1).

    template <int L>
    constexpr fixed<L> atan_series(fixed<L> const& u) noexcept
    {
        fixed<L> const u2 = multiply(u, u);
        fixed<L> power = u, sum = u;
        for (std::uint64_t n = 1; !power.is_zero(); ++n)
        {
            power = multiply(power, u2);
            power.negative = !power.negative && !power.is_zero();
            sum = add(sum, divide(power, 2 * n + 1));
        }
        return sum;
    }

    // atan z, z >= 0, z < 2^15.
    template <int L>
    constexpr fixed<L> atan_fixed(fixed<L> z) noexcept
    {
        fixed<L> const one = from_integer<L>(1);
        bool const invert = compare_magnitude(z, one) > 0;
        if (invert)
            z = divide(one, z);
        fixed<L> const tan_pi_8 = from_double<L>(0x1.a827999fcef32p-2);
        fixed<L> value;
        if (compare_magnitude(z, tan_pi_8) > 0)
            value = add(shift_right(half_pi<L>(), 1), atan_series(divide(subtract(z, one), add(z, one))));
        else
            value = atan_series(z);
        return invert ? subtract(half_pi<L>(), value) : value;
    }

    // z Σ (−z²)^n/(2n+1) / z, z petit (|z| < 2^-3).
    template <int L>
    constexpr fixed<L> atan_ratio(fixed<L> const& z) noexcept
    {
        fixed<L> const z2 = multiply(z, z);
        fixed<L> power = from_integer<L>(1), h = power;
        for (std::uint64_t n = 1; !power.is_zero(); ++n)
        {
            power = multiply(power, z2);
            power.negative = !power.negative && !power.is_zero();
            h = add(h, divide(power, 2 * n + 1));
        }
        return h;
    }

    template <binary_format Format, int L>
    constexpr decision atan_at(double x) noexcept
    {
        bool const negative = x < 0;
        double const a = negative ? -x : x;
        int q = 0;
        fixed<L> const M = normalized_mantissa<L>(a, q);            // a = M 2^(q + 53)
        if (a < 0x1p-4)
        {
            fixed<L> const h = atan_ratio(from_double<L>(a));
            return with_sign<Format>(decide<Format>(multiply(h, M), 8192, q + 53), negative);
        }
        fixed<L> z;
        if (a <= 1.0)
            z = from_double<L>(a);
        else
            z = q + 53 < fixed<L>::fraction_bits ? shift_right(divide(from_integer<L>(1), M), q + 53) : fixed<L>{};
        fixed<L> value = a <= 1.0 ? atan_fixed(z) : subtract(half_pi<L>(), atan_fixed(z));
        return with_sign<Format>(decide<Format>(value, 8192, 0), negative);
    }

    // atan2(y, x), y et x finis non nuls.
    template <binary_format Format, int L>
    constexpr decision atan2_at(double y, double x) noexcept
    {
        bool const y_negative = y < 0, x_negative = x < 0;
        int qy = 0, qx = 0;
        fixed<L> const My = normalized_mantissa<L>(y_negative ? -y : y, qy);
        fixed<L> const Mx = normalized_mantissa<L>(x_negative ? -x : x, qx);
        fixed<L> const Q = divide(My, Mx);                          // dans (1/2, 2)
        int const D = qy - qx;                                      // |y/x| = Q 2^D
        fixed<L> const pi = add(half_pi<L>(), half_pi<L>());
        if (D <= -5)                                                // |y/x| < 2^-3 : petit angle
        {
            fixed<L> const z = -D < fixed<L>::fraction_bits ? shift_right(Q, -D) : fixed<L>{};
            fixed<L> const p = multiply(atan_ratio(z), Q);          // atan(|y/x|) / 2^D
            if (!x_negative)
                return with_sign<Format>(decide<Format>(p, 8192, D), y_negative);
            fixed<L> const angle = subtract(pi, -D < fixed<L>::fraction_bits ? shift_right(p, -D) : fixed<L>{});
            return with_sign<Format>(decide<Format>(angle, 8192, 0), y_negative);
        }
        fixed<L> angle;
        if (D >= 5)                                                 // |y/x| > 8 : π/2 − atan(|x/y|)
        {
            fixed<L> const w = D < fixed<L>::fraction_bits ? shift_right(divide(Mx, My), D) : fixed<L>{};
            angle = subtract(half_pi<L>(), atan_fixed(w));
        }
        else
        {
            fixed<L> z = Q;
            for (int i = 0; i < D; ++i)
                z = add(z, z);
            if (D < 0)
                z = shift_right(z, -D);
            angle = atan_fixed(z);
        }
        if (x_negative)
            angle = subtract(pi, angle);
        return with_sign<Format>(decide<Format>(angle, 8192, 0), y_negative);
    }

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
    WSL_EF_ZIV(sin)
    WSL_EF_ZIV(cos)
    WSL_EF_ZIV(tan)
    WSL_EF_ZIV(atan)

    template <binary_format Format>
    constexpr std::uint64_t pow(double x, double y) noexcept
    {
        if (auto const d = pow_at<Format, 2>(x, y); d.decided)
            return d.bits;
        if (auto const d = pow_at<Format, 4>(x, y); d.decided)
            return d.bits;
        if (auto const d = pow_at<Format, 6>(x, y); d.decided)
            return d.bits;
        if (auto const d = pow_at<Format, 12>(x, y); d.decided)
            return d.bits;
        return pow_at<Format, 16>(x, y).bits;
    }

    template <binary_format Format>
    constexpr std::uint64_t atan2(double y, double x) noexcept
    {
        if (auto const d = atan2_at<Format, 2>(y, x); d.decided)
            return d.bits;
        if (auto const d = atan2_at<Format, 4>(y, x); d.decided)
            return d.bits;
        if (auto const d = atan2_at<Format, 6>(y, x); d.decided)
            return d.bits;
        if (auto const d = atan2_at<Format, 12>(y, x); d.decided)
            return d.bits;
        return atan2_at<Format, 16>(y, x).bits;
    }
#undef WSL_EF_ZIV
}
