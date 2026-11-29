#pragma once

#include <wsl/modes.hpp>

// Fonctions élémentaires bit-exactes : même résultat au bit près sur toute
// plateforme (voir detail/fp.hpp pour les conditions), constexpr.
//
//   exp, exp2, expm1     log, log2, log10, log1p     pow
//
// En double, erreur < 0,51 ulp ; en float, calcul en double puis un seul arrondi
// (erreur < 0,5 + 2^-28 ulp). Les erreurs maximales mesurées contre mpmath sont
// vérifiées par tests/test_special_elementary.cpp. Cas limites ceux de <cmath>
// (Annexe F de C) : exp(±0) = 1, exp(+∞) = +∞, exp(−∞) = +0, expm1(±0) = ±0,
// expm1(−∞) = −1 ; log(1) = +0, log(±0) = −∞, log(+∞) = +∞, log(x < 0) = NaN,
// log1p(±0) = ±0, log1p(−1) = −∞ ; NaN donne NaN.
//
// Règle d'écriture (design/interfaces.md, décision 38) : tout produit dont le résultat entre
// dans une addition ou une soustraction passe par mul<R> (barrière en mode portable, fusion
// permise en mode déterministe) ou, si l'algorithme s'appuie sur sa valeur arrondie, par
// unfused_mul (jamais fusionné). Modes : détail dans detail/moded.hpp.

#include <wsl/floating_point_arithmetic/detail/primitives.hpp>
#include <wsl/elementary_functions/detail/accurate.hpp>
#include <wsl/elementary_functions/detail/rounding_test.hpp>
#include <wsl/elementary_functions/detail/exponential_tables.hpp>
#include <wsl/elementary_functions/detail/moded.hpp>

#include <concepts>
#include <cstdint>
#include <type_traits>

// Couche du dessous : les primitives flottantes.
namespace wsl::inline WSL_DEFAULTS::elementary_functions::detail
{
    using namespace floating_point_arithmetic::detail;
}

namespace wsl::inline WSL_DEFAULTS::elementary_functions
{
    namespace detail
    {
        // -------------------------------------------------------------------
        // Noyaux de la famille exponentielle.
        //
        // x = k ln2/N + r, |r| <= ln2/(2N), N = 128, k = N e + j :
        //     exp(x) = 2^e · 2^(j/N) · exp(r).
        // 2^(j/N) vient d'une table en double-double (T_hi + T_lo). Réduction de
        // Cody–Waite : k ln2/N est exact (ln2/N sur 35 bits, |k| < 2^18), et
        // x − k ln2_hi aussi (lemme de Sterbenz). r est rendu en double-double
        // (r_hi + r_lo), dont seul expm1 a besoin.
        // -------------------------------------------------------------------
        struct exp_reduction
        {
            std::int64_t k;
            double r_hi, r_lo;
        };

        // Mode R (décision 38) : barrières de portabilité selon R ; justesse toujours. Le
        // défaut portable garde le comportement des appelants pas encore convertis.
        template <reproducibility_mode R = portable_t>
        constexpr exp_reduction reduce_exp(double x) noexcept
        {
            double const z = mul<R>(x, exp_inv_ln2_n);              // k à une unité près : sans effet
            auto const k = static_cast<std::int64_t>(z < 0 ? z - 0.5 : z + 0.5);
            double const kd = static_cast<double>(k);
            double const a = x - mul<R>(kd, exp_ln2_n_hi);          // exact : fusionné ou non, même valeur
            double const b = unfused_mul(kd, exp_ln2_n_lo);         // justesse : la paire (r_hi, r_lo) ci-dessous
            double const r_hi = a - b;
            return {k, r_hi, (a - r_hi) - b};                       // Fast2Sum : |a| >= |b|
        }

        constexpr int exp_index(std::int64_t k) noexcept
        {
            return static_cast<int>(k & ((std::int64_t{1} << exp_table_bits) - 1));
        }

        constexpr int exp_exponent(std::int64_t k) noexcept
        {
            return static_cast<int>(k >> exp_table_bits);           // division entière par défaut
        }

        // 2^e · (t_hi + tail), avec t_hi + tail dans [0,99 ; 2) : un seul arrondi,
        // résultats sous-normaux compris.
        template <reproducibility_mode R = portable_t>
        constexpr double scale_exp(double t_hi, double tail, int e) noexcept
        {
            if (e >= -1022)
            {
                double const y = t_hi + tail;
                if (e > 1023)                                       // résultat juste sous DBL_MAX
                    return mul<R>(mul<R>(y, power_of_two(1023)), 2.0);   // produits rendus (l'appelant peut les additionner)
                return mul<R>(y, power_of_two(e));
            }

            // Résultat sous-normal. Arrondir y à 53 bits puis le ramener dans la
            // zone sous-normale, de précision moindre, arrondirait deux fois
            // (jusqu'à 0,75 ulp). On travaille donc sur y = résultat · 2^1022, dans
            // (0, 1) : 1 + y arrondit au bit voulu (2^-52, soit 2^-1074 une fois
            // remis à l'échelle), et l'erreur de chaque étape est reportée, si bien
            // que le résultat n'est arrondi qu'une fois. La remise à l'échelle
            // finale est exacte.
            double const scale = power_of_two(e + 1022);             // e + 1022 dans [-58, -1]
            double const a = mul<R>(scale, t_hi);                   // exacts : puissance de 2
            double const b = mul<R>(scale, tail);
            double const y = a + b;
            double const y_error = (a - y) + b;                     // exacte, |a| >= |b|
            double const high = 1.0 + y;
            double const low = ((1.0 - high) + y) + y_error;
            return mul<R>((high + low) - 1.0, 0x1p-1022);
        }

        // 2^e 2^(j/N) exp(r) pour k = N e + j. exp(r) − 1 : Taylor de degré 5
        // (reste < 2^-60 sur l'intervalle). T_hi + (T_lo + T_hi p) n'est arrondi
        // qu'une fois, d'où une erreur à peine supérieure à 1/2 ulp.
        template <reproducibility_mode R = portable_t>
        constexpr double exp_finish(std::int64_t k, double r) noexcept
        {
            // exp(r) − 1 = r + r²/2 + r³/6 + r⁴/24 + r⁵/120
            double const r2 = r * r;
            double const p = r + mul<R>(r2, 0x1p-1 + mul<R>(r, 0x1.5555555555555p-3
                                       + mul<R>(r, 0x1.5555555555555p-5 + mul<R>(r, 0x1.1111111111111p-7))));
            int const j = exp_index(k);
            double const t_hi = exp_table[j][0];
            return scale_exp<R>(t_hi, exp_table[j][1] + mul<R>(t_hi, p), exp_exponent(k));
        }

        // -------------------------------------------------------------------
        // Noyau de la famille logarithme.
        //
        // x = 2^e z avec z dans [√2/2, √2), puis z = c (1 + r) avec c = j/512 :
        //     log(x) = e ln2 + log(c) + log1p(r),  |r| < 2^-9,5.
        //
        // - Réduction sans branche, en arithmétique entière sur les bits de x : z
        //   garde la mantisse de x, e est l'exposant décalé de sorte que z tombe
        //   dans [√2/2, √2). Près de 1, e = 0 : pas d'annulation entre e ln2 et
        //   log(z).
        // - j = round(512 z) par l'astuce du décalage (2^52 · 1,5) : sans
        //   conversion.
        // - z − c est exact (Sterbenz). r est obtenu en double-double sans
        //   division : r_hi = (z − c)·(1/c), 1/c tabulé, puis le résidu
        //   z − c − r_hi·c, exact par un produit de Dekker (c n'a que 10 bits),
        //   donne r_lo.
        // - log(c) est tabulé en deux parties, hi multiple de 2^-42 comme e ln2_hi :
        //   w = e ln2_hi + log(c)_hi est exact. Puis |w| >= |r| (ou w = 0 quand
        //   c = 1), d'où une somme exacte w + r_hi en trois opérations (Fast2Sum).
        // - log1p(r) − r : Taylor de degré 7 (reste < 2^-69 relativement à r),
        //   évalué par le schéma d'Estrin, dont les termes se calculent en
        //   parallèle.
        // Le logarithme est rendu en double-double (hi + lo) : log l'arrondit en
        // une addition, log2, log10 et log1p le prolongent.
        // -------------------------------------------------------------------

        // log1p(r) − r pour |r| < 2^-9,5 : Taylor de degré 7, Estrin.
        //     r² [(−1/2 + r/3) + r² (−1/4 + r/5) + r⁴ (−1/6 + r/7)]
        template <reproducibility_mode R = portable_t>
        constexpr double log1p_minus_identity(double r) noexcept
        {
            double const rr = r * r;
            double const p01 = -0x1p-1 + mul<R>(r, 0x1.5555555555555p-2);
            double const p23 = -0x1p-2 + mul<R>(r, 0x1.999999999999ap-3);
            double const p45 = -0x1.5555555555555p-3 + mul<R>(r, 0x1.2492492492492p-3);
            return mul<R>(rr, (p01 + mul<R>(rr, p23)) + mul<R>(rr * rr, p45));
        }

        // Cas à part : renvoie vrai, avec le résultat, si x n'est pas un réel > 0
        // fini ; sinon met dans ix les bits de x, remis à l'échelle s'il est
        // sous-normal. Un seul test pour tous les cas : x <= 0 (le bit de signe
        // rend les bits très grands), sous-normal, +∞ ou NaN.
        constexpr bool log_special_case(double x, std::uint64_t& ix, double& result) noexcept
        {
            ix = bits(x);
            if (ix - 0x0010000000000000 >= 0x7fe0000000000000) [[unlikely]]
            {
                if (!(x == x))
                    result = opaque(x + x);                         // NaN
                else if (x == 0)
                    result = -infinity;
                else if (x < 0)
                    result = quiet_nan;
                else if (x == infinity)
                    result = x;
                else
                {
                    ix = bits(x * 0x1p52) - (std::uint64_t{52} << 52);   // sous-normal : x · 2^52
                    return false;
                }
                return true;
            }
            return false;
        }

        template <reproducibility_mode R = portable_t>
        constexpr double_double log_kernel(std::uint64_t ix) noexcept
        {
            constexpr std::uint64_t half_sqrt2 = 0x3fe6a09e667f3bcd;   // bits de √2/2
            std::uint64_t const offset = ix - half_sqrt2;
            auto const e = static_cast<int>(static_cast<std::int64_t>(offset) >> 52);
            double const z = from_bits(ix - (offset & (std::uint64_t{0xfff} << 52)));   // dans [√2/2, √2)

            constexpr double shift = 0x1.8p52;                      // ulp 1 : t − shift = round(512 z)
            constexpr double scale = static_cast<double>(1 << log_table_bits);
            double const t = mul<R>(z, scale) + shift;                // produit exact
            auto const j = static_cast<int>(bits(t) - bits(shift)); // dans [362, 724]
            double const c = mul<R>(t - shift, 1.0 / scale);          // exact, mais entre dans z − c
            double const d = z - c;                                 // exact

            auto const& entry = log_table[j - log_table_first];
            double const inverse_c = entry[2];
            double const r_hi = unfused_mul(d, inverse_c);       // justesse : découpé puis corrigé ci-dessous
            auto const [r1, r2] = split(r_hi);
            double const r_lo = mul<R>((d - mul<R>(r1, c)) - mul<R>(r2, c), inverse_c);

            double const q = log1p_minus_identity<R>(r_hi);

            double const ed = static_cast<double>(e);
            double const w = mul<R>(ed, log_ln2_hi) + entry[0];      // exact
            double const s = w + r_hi;
            double const s_error = (w - s) + r_hi;                  // exact : |w| >= |r_hi| ou w = 0
            double const tail = (mul<R>(ed, log_ln2_lo) + entry[1]) + r_lo;
            return {s, (s_error + tail) + q};
        }

        // log(x) en double-double précis à environ 2^-80 en absolu (2^-72 en
        // relatif près de 1), pour pow : même réduction que log_kernel, mais −r²/2
        // exact (produit de Dekker), le terme croisé −r_hi r_lo, le reste r³ (…)
        // en Taylor jusqu'à r⁸ (reste < 2^-88), et des sommes exactes.
        template <reproducibility_mode R = portable_t>
        constexpr double_double log_accurate(std::uint64_t ix) noexcept
        {
            constexpr std::uint64_t half_sqrt2 = 0x3fe6a09e667f3bcd;
            std::uint64_t const offset = ix - half_sqrt2;
            auto const e = static_cast<int>(static_cast<std::int64_t>(offset) >> 52);
            double const z = from_bits(ix - (offset & (std::uint64_t{0xfff} << 52)));

            constexpr double shift = 0x1.8p52;
            constexpr double scale = static_cast<double>(1 << log_table_bits);
            double const t = mul<R>(z, scale) + shift;
            auto const j = static_cast<int>(bits(t) - bits(shift));
            double const c = mul<R>(t - shift, 1.0 / scale);
            double const d = z - c;

            auto const& entry = log_table[j - log_table_first];
            double const inverse_c = entry[2];
            double const r_hi = unfused_mul(d, inverse_c);       // justesse : découpé puis corrigé ci-dessous
            auto const [r1, r2] = split(r_hi);
            double const r_lo = mul<R>((d - mul<R>(r1, c)) - mul<R>(r2, c), inverse_c);

            // log1p(r) = r − r²/2 + r³ [1/3 − r/4 + r²/5 − r³/6 + r⁴/7 − r⁵/8]
            double const r = r_hi;
            auto const [rr, rr_error] = two_product(r, r);
            double const r2v = r * r;
            double const c01 = 0x1.5555555555555p-2 + mul<R>(r, -0x1p-2);
            double const c23 = 0x1.999999999999ap-3 + mul<R>(r, -0x1.5555555555555p-3);
            double const c45 = 0x1.2492492492492p-3 + mul<R>(r, -0x1p-3);
            double const cubic = mul<R>(r * r2v, (c01 + mul<R>(r2v, c23)) + mul<R>(r2v * r2v, c45));

            double const ed = static_cast<double>(e);
            double const w = mul<R>(ed, log_ln2_hi) + entry[0];      // exact
            double const s1 = w + r_hi;
            double const e1 = (w - s1) + r_hi;                      // exact : |w| >= |r_hi| ou w = 0
            auto const [s2, e2] = two_sum(s1, mul<R>(-0.5, rr));      // −r²/2 : exact
            double const small = (mul<R>(ed, log_ln2_lo) + entry[1]) + (r_lo - mul<R>(0.5, rr_error));
            double const lo = ((e1 + e2) + small) + (cubic - mul<R>(r, r_lo));
            double const hi = s2 + lo;
            return {hi, (s2 - hi) + lo};                            // Fast2Sum
        }

        // 2^e 2^(j/N) exp(r + t) pour k = N e + j, t petit (|t| < 2^-40) :
        // exp(r + t) − 1 ≈ p(r) + t + r t, le terme croisé r t valant jusqu'à une
        // demi-ulp.
        // exp(x) = 2^e (t_hi + tail) avant l'arrondi final, t_hi + tail dans
        // [0,99 ; 2), précis à 2^-60 près relativement : pour qui doit encore
        // multiplier le résultat (erfc).
        struct exp_parts
        {
            double t_hi, tail;
            int e;
        };

        template <reproducibility_mode R = portable_t>
        constexpr exp_parts exp_parts_dd(std::int64_t k, double r, double t) noexcept
        {
            double const r2 = r * r;
            double const p = r + ((t + mul<R>(r, t)) + mul<R>(r2, 0x1p-1 + mul<R>(r, 0x1.5555555555555p-3
                                       + mul<R>(r, 0x1.5555555555555p-5 + mul<R>(r, 0x1.1111111111111p-7)))));
            int const j = exp_index(k);
            double const t_hi = exp_table[j][0];
            return {t_hi, exp_table[j][1] + mul<R>(t_hi, p), exp_exponent(k)};
        }

        template <reproducibility_mode R = portable_t>
        constexpr double exp_finish_dd(std::int64_t k, double r, double t) noexcept
        {
            auto const [t_hi, tail, e] = exp_parts_dd<R>(k, r, t);
            return scale_exp<R>(t_hi, tail, e);
        }

        // Entier ? Impair ? (y fini.)
        struct integer_class
        {
            bool integer, odd;
        };

        constexpr integer_class classify_integer(double y) noexcept
        {
            double const a = y < 0 ? -y : y;
            if (a >= 0x1p53)
                return {true, false};                               // tous pairs
            if (a >= 0x1p52)
                return {true, (static_cast<std::int64_t>(a) & 1) != 0};
            double const rounded = (a + 0x1p52) - 0x1p52;           // entier le plus proche
            bool const integer = rounded == a;
            return {integer, integer && (static_cast<std::int64_t>(a) & 1) != 0};
        }

        // log(x) · (c_hi + c_lo), le produit en double-double, arrondi une fois.
        template <reproducibility_mode R = portable_t>
        constexpr double log_times(double x, double c_hi, double c_lo) noexcept
        {
            std::uint64_t ix = 0;
            double special = 0;
            if (log_special_case(x, ix, special))
                return special;                                     // ±∞, NaN : inchangés (c > 0)
            auto const [hi, lo] = log_kernel<R>(ix);
            auto const [p, p_error] = two_product(hi, c_hi);
            return p + ((p_error + mul<R>(hi, c_lo)) + mul<R>(lo, c_hi));
        }
    }

    // -----------------------------------------------------------------------
    // exp, exp2, expm1
    // -----------------------------------------------------------------------
    namespace detail
    {
        template <reproducibility_mode R >
        constexpr double exp(double x) noexcept
        {
        using namespace detail;
        if (!(x == x))
            return detail::opaque(x + x);                                           // NaN
        if (x > 0x1.62e42fefa39efp+9)                               // > ln(DBL_MAX) : +∞
            return infinity;
        if (x < -746.0)                                             // exp(x) < 2^-1076 : +0
            return 0.0;
        auto const [k, r, r_lo] = reduce_exp<R>(x);
        return exp_finish<R>(k, r);
        }
    }

    // 2^x : x = k/N + f, réduction exacte (N = 128 est une puissance de 2), puis
    // 2^f = exp(f ln2), |f ln2| <= ln2/(2N) : le noyau de exp. 2^n est exact pour
    // tout entier n.
    namespace detail
    {
        template <reproducibility_mode R >
        constexpr double exp2(double x) noexcept
        {
        using namespace detail;
        if (!(x == x))
            return detail::opaque(x + x);
        if (x >= 1024.0)
            return infinity;
        if (x < -1080.0)                                            // 2^x < 2^-1076 : +0
            return 0.0;
        constexpr double shift = 0x1.8p52;
        double const t = mul<R>(x, 128.0) + shift;                  // produit exact
        auto const k = static_cast<std::int64_t>(bits(t) - bits(shift));   // round(128 x)
        double const f = x - mul<R>(t - shift, 0x1p-7);             // exact (Sterbenz)
        return exp_finish<R>(k, mul<R>(f, ln2_hi));
        }
    }

    // e^x − 1, précis aussi quand le résultat est petit. Même réduction que exp,
    // r gardé en double-double, exp(r) − 1 en Taylor de degré 7 (reste < 2^-84) :
    //     2^e T (1 + p) − 1 = (2^e T_hi − 1) + 2^e T_hi r_hi + 2^e [T_hi p_lo + T_lo (1 + p)],
    // les deux premiers termes ajoutés exactement (two_sum, produit de Dekker), si
    // bien que les annulations entre eux ne coûtent rien.
    namespace detail
    {
        template <reproducibility_mode R >
        constexpr double expm1(double x) noexcept
        {
        using namespace detail;
        if (!(x == x))
            return detail::opaque(x + x);
        if (x > 0x1.62e42fefa39efp+9)
            return infinity;
        if (x < -38.0)                                              // e^x < 2^-54 : −1 + e^x s'arrondit à −1
            return -1.0;
        if (x > -0x1p-54 && x < 0x1p-54)                            // x + x²/2 s'arrondit à x ; ±0 compris
            return x;

        auto const [k, r_hi, r_lo] = reduce_exp<R>(x);
        int const j = exp_index(k);
        int const e = exp_exponent(k);                              // dans [-55, 1024]
        double const t_hi = exp_table[j][0];
        double const t_lo = exp_table[j][1];

        // exp(r) − 1 = r + r² [(1/2 + r/6) + r² (1/24 + r/120) + r⁴ (1/720 + r/5040)] = r_hi + p_lo
        double const r = r_hi;
        double const rr = r * r;
        double const a = 0x1p-1 + mul<R>(r, 0x1.5555555555555p-3);
        double const b = 0x1.5555555555555p-5 + mul<R>(r, 0x1.1111111111111p-7);
        double const c = 0x1.6c16c16c16c17p-10 + mul<R>(r, 0x1.a01a01a01a01ap-13);
        double const p_lo = r_lo + mul<R>(rr, (a + mul<R>(rr, b)) + mul<R>(rr * rr, c));

        if (e > 60)                                                 // e^x > 2^60 : le −1 est négligeable
            return scale_exp<R>(t_hi, t_lo + mul<R>(t_hi, r_hi + p_lo), e);

        double const scale = power_of_two(e);
        auto const [s, s_error] = two_sum(mul<R>(scale, t_hi), -1.0);       // exact : puissance de 2
        auto const [m, m_error] = two_product(t_hi, r_hi);
        auto const [s2, s2_error] = two_sum(s, mul<R>(scale, m));           // exact : puissance de 2
        double const rest = mul<R>(scale, (m_error + mul<R>(t_hi, p_lo)) + mul<R>(t_lo, 1.0 + (r_hi + p_lo)));
        return s2 + ((s2_error + s_error) + rest);
        }
    }

    // -----------------------------------------------------------------------
    // exp, exp2, expm1 correctement arrondies (wsl::exact ; méthode de Ziv, décision 41).
    //
    // Voie rapide : la valeur en double-double (h, l), d'erreur relative ε ≤ 2^-64 (bornes
    // ci-dessous, marge d'un facteur 4) ; si h + (l ± ε|h|) s'arrondissent tous deux à h, c'est
    // l'arrondi correct (environ un appel sur mille échoue). Sinon, et pour les résultats
    // sous-normaux, voie précise (detail/accurate.hpp). L'arrondi correct est unique : le mode de
    // reproductibilité ne change que la vitesse, pas le résultat.
    // -----------------------------------------------------------------------
    namespace detail
    {
        inline constexpr double fast_path_error = 0x1p-64;

        // 2^e 2^(j/N) exp(r_hi + r_lo), k = N e + j, |r| <= ln2/(2N) ≈ 2^-8,5, en double-double :
        // vrai et (h, l) à 2^e près si e dans [-1021, 1024] (résultat normal).
        // Erreurs relatives : Taylor de degré 6 (reste r⁷/5040 < 2^-71), Horner et r² (< 2^-68),
        // terme croisé r_hi r_lo omis (< 2^-70), sommes du bas (< 2^-67), table (2^-106),
        // réduction (< 2^-78) : moins de 2^-66 en tout. two_product(T_hi, r_hi) : exact sauf r
        // minuscule (|r| < 2^-970), où son erreur est négligeable devant le résultat (≈ 1).
        template <reproducibility_mode R>
        constexpr bool exp_double_double(std::int64_t k, double r_hi, double r_lo, double& h, double& l) noexcept
        {
            int const e = exp_exponent(k);
            if (e < -1021 || e > 1024)
                return false;
            double const r = r_hi;
            double const r2 = r * r;
            double const c = 0x1p-1 + mul<R>(r, 0x1.5555555555555p-3 + mul<R>(r, 0x1.5555555555555p-5
                             + mul<R>(r, 0x1.1111111111111p-7 + mul<R>(r, 0x1.6c16c16c16c17p-10))));
            double const s = r_lo + mul<R>(r2, c);                  // exp(r) − 1 = r_hi + s
            int const j = exp_index(k);
            double const t_hi = exp_table[j][0], t_lo = exp_table[j][1];
            auto const [m, m_error] = two_product(t_hi, r_hi);
            auto const [h1, e1] = two_sum(t_hi, m);
            double const lo = ((t_lo + mul<R>(t_hi, s)) + (e1 + m_error)) + mul<R>(t_lo, r_hi + s);
            auto const [hh, ll] = fast_two_sum(h1, lo);
            h = hh;
            l = ll;
            return true;
        }

        // h 2^e, e dans [-1021, 1024] : exact (h dans [0,99 ; 2)).
        template <reproducibility_mode R>
        constexpr double scale_normal(double h, int e) noexcept
        {
            return e > 1023 ? mul<R>(mul<R>(h, power_of_two(1023)), 2.0) : mul<R>(h, power_of_two(e));
        }

        template <reproducibility_mode R>
        constexpr double exp_exact(double x) noexcept
        {
            if (!(x == x))
                return opaque(x + x);
            if (x > 0x1.62e42fefa39efp+9)
                return infinity;
            if (x < -746.0)
                return 0.0;
            auto const [k, r_hi, r_lo] = reduce_exp<R>(x);
            double h = 0, l = 0;
            if (exp_double_double<R>(k, r_hi, r_lo, h, l) && rounding_decided<R>(h, l, fast_path_error))
                return scale_normal<R>(h, exp_exponent(k));
            return from_bits(accurate::exp<binary64>(x));
        }

        // 2^x : x = k/N + f exact, r = f ln 2 en double-double (f ln2_lo : erreur < 2^-110).
        template <reproducibility_mode R>
        constexpr double exp2_exact(double x) noexcept
        {
            if (!(x == x))
                return opaque(x + x);
            if (x >= 1024.0)
                return infinity;
            if (x < -1080.0)
                return 0.0;
            constexpr double shift = 0x1.8p52;
            double const t = mul<R>(x, 128.0) + shift;
            auto const k = static_cast<std::int64_t>(bits(t) - bits(shift));
            double const f = x - mul<R>(t - shift, 0x1p-7);
            auto const [r_hi, r_error] = two_product(f, ln2_hi);
            auto const [rh, rl] = fast_two_sum(r_hi, r_error + mul<R>(f, ln2_lo));
            double h = 0, l = 0;
            if (exp_double_double<R>(k, rh, rl, h, l) && rounding_decided<R>(h, l, fast_path_error))
                return scale_normal<R>(h, exp_exponent(k));
            return from_bits(accurate::exp2<binary64>(x));
        }

        // s ← c + y s en double-double (c = c_hi + c_lo), |y s| < |c| : erreur ≈ 2^-104 |s|.
        template <reproducibility_mode R>
        constexpr void horner_step_dd(double y, double c_hi, double c_lo, double& s_hi, double& s_lo) noexcept
        {
            auto const [p, p_error] = two_product(y, s_hi);
            double const p_lo = p_error + mul<R>(y, s_lo);
            auto const [u, u_error] = fast_two_sum(c_hi, p);
            auto const [v, v_lo] = fast_two_sum(u, u_error + (c_lo + p_lo));
            s_hi = v;
            s_lo = v_lo;
        }

        // e^x − 1. |x| < 2^-54 : x (arrondi correct). |x| < 1/16 : Taylor, coefficients 1/(n+1)!
        // tabulés en double-double (sans division), termes de poids relatif < 2^-28 en double :
        // ε ≤ 2^-79, retenue 2^-76 (voir plus bas). Sinon exp(x) − 1 depuis exp en double-double :
        // l'erreur relative est multipliée par e^x/|e^x − 1| ≤ 16,5, d'où ε ≤ 2^-61,9.
        template <reproducibility_mode R>
        constexpr double expm1_exact(double x) noexcept
        {
            if (!(x == x))
                return opaque(x + x);
            if (x > 0x1.62e42fefa39efp+9)
                return infinity;
            if (x < -38.0)
                return -1.0;                                        // −1 + e^x, e^x < 2^-54 : arrondi à −1
            double const a = x < 0 ? -x : x;
            if (a < 0x1p-54)
                return x;
            double h = 0, l = 0;
            double epsilon = 0x1p-76;
            if (a < 0x1p-4)
            {
                // e^x − 1 = x g(x), g = Σ x^n/(n+1)! : les termes de poids relatif > 2^-28 en
                // double-double (Horner), les autres en double (erreur < 2^-80). |x| < 2^-8 : n ≤ 2
                // en double-double, 3 ≤ n ≤ 9 en double (reste < 2^-105) ; sinon n ≤ 4, puis 5 ≤ n ≤ 13
                // (reste < 2^-96). Pas en double-double < 2^-100 : ε ≤ 2^-79, retenue 2^-76.
                constexpr double c[][2] = {{0x1.0000000000000p+0, 0.0}, {0x1.0000000000000p-1, 0.0},
                                           {0x1.5555555555555p-3, 0x1.5555555555555p-57},
                                           {0x1.5555555555555p-5, 0x1.5555555555555p-59},
                                           {0x1.1111111111111p-7, 0x1.1111111111111p-63},
                                           {0x1.6c16c16c16c17p-10, -0x1.f49f49f49f49fp-65},
                                           {0x1.a01a01a01a01ap-13, 0x1.a01a01a01a01ap-73},
                                           {0x1.a01a01a01a01ap-16, 0x1.a01a01a01a01ap-76},
                                           {0x1.71de3a556c734p-19, -0x1.c154f8ddc6c00p-73},
                                           {0x1.27e4fb7789f5cp-22, 0x1.cbbc05b4fa99ap-76},
                                           {0x1.ae64567f544e4p-26, -0x1.c062e06d1f209p-80},
                                           {0x1.1eed8eff8d898p-29, -0x1.2aec959e14c06p-83},
                                           {0x1.6124613a86d09p-33, 0x1.f28e0cc748ebep-87},
                                           {0x1.93974a8c07c9dp-37, 0x1.05d6f8a2efd1fp-92}};
                int const head = a < 0x1p-8 ? 3 : 5, last = a < 0x1p-8 ? 9 : 13;
                double t = c[last][0];
                for (int n = last - 1; n >= head; --n)
                    t = c[n][0] + mul<R>(x, t);
                double s_hi = t, s_lo = 0.0;
                for (int n = head - 1; n >= 0; --n)
                    horner_step_dd<R>(x, c[n][0], c[n][1], s_hi, s_lo);
                auto const [p, p_error] = two_product(x, s_hi);     // |x| >= 2^-54 : exact
                auto const [hh, ll] = fast_two_sum(p, p_error + mul<R>(x, s_lo));
                h = hh;
                l = ll;
            }
            else
            {
                auto const [k, r_hi, r_lo] = reduce_exp<R>(x);
                double eh = 0, el = 0;
                if (!exp_double_double<R>(k, r_hi, r_lo, eh, el))
                    return from_bits(accurate::expm1<binary64>(x));
                int const e = exp_exponent(k);
                if (e > 1023)
                    return from_bits(accurate::expm1<binary64>(x));
                double const scale = power_of_two(e);
                eh = mul<R>(eh, scale);                             // exacts : résultat normal
                el = mul<R>(el, scale);
                auto const [s, s_error] = two_sum(eh, -1.0);
                auto const [hh, ll] = fast_two_sum(s, s_error + el);
                h = hh;
                l = ll;
                epsilon = 0x1p-61;
            }
            if (rounding_decided<R>(h, l, epsilon))
                return h;
            return from_bits(accurate::expm1<binary64>(x));
        }

#define WSL_EF_EXACT_FLOAT(name)                                                                                       template <reproducibility_mode R>                                                                              constexpr float name##_exact_float(float x) noexcept                                                           {                                                                                                                  double const d = name##_exact<R>(static_cast<double>(x));                                                      if (!float_midpoint(d))                                                                                            return static_cast<float>(d);                                                                              return std::bit_cast<float>(static_cast<std::uint32_t>(accurate::name<binary32>(static_cast<double>(x))));         }
        WSL_EF_EXACT_FLOAT(exp)
        WSL_EF_EXACT_FLOAT(exp2)
        WSL_EF_EXACT_FLOAT(expm1)
#undef WSL_EF_EXACT_FLOAT
    }

    // -----------------------------------------------------------------------
    // log, log2, log10, log1p
    // -----------------------------------------------------------------------
    namespace detail
    {
    template <reproducibility_mode R>
    constexpr double log(double x) noexcept
    {
        std::uint64_t ix = 0;
        double special = 0;
        if (detail::log_special_case(x, ix, special))
            return special;
        auto const [hi, lo] = detail::log_kernel<R>(ix);
        return hi + lo;
    }
    }

    // log(x) · (1/ln 2) en double-double : log2(2^n) = n exactement.
    namespace detail
    {
    template <reproducibility_mode R>
    constexpr double log2(double x) noexcept
    {
        return detail::log_times<R>(x, detail::inv_ln2_hi, detail::inv_ln2_lo);
    }
    }

    namespace detail
    {
    template <reproducibility_mode R>
    constexpr double log10(double x) noexcept
    {
        return detail::log_times<R>(x, detail::inv_ln10_hi, detail::inv_ln10_lo);
    }
    }

    // log(1 + x), précis aussi pour x petit.
    // - |x| < 2^-10 : x + (log1p(x) − x) directement, avec le polynôme de log ; x
    //   reste exact, un seul arrondi. (Passer par 1 + x ne garderait que quelques
    //   bits de x, et la correction aurait presque la taille du résultat.)
    // - sinon : 1 + x = u + u_error exactement (two_sum), puis
    //   log(1 + x) = log(u) + log1p(u_error/u) ≈ log(u) + u_error/u, le terme
    //   négligé étant inférieur à 2^-106 relativement.
    namespace detail
    {
    template <reproducibility_mode R>
    constexpr double log1p(double x) noexcept
    {
        using namespace detail;
        if (!(x == x))
            return detail::opaque(x + x);
        if (x == 0)
            return x;                                               // garde le signe de −0
        if (x < -1.0)
            return quiet_nan;
        if (x == -1.0)
            return -infinity;
        if (x == infinity)
            return x;
        if (x > -0x1p-10 && x < 0x1p-10)
            return x + log1p_minus_identity<R>(x);
        auto const [u, u_error] = two_sum(1.0, x);                  // u >= 2^-53 : normal
        auto const [hi, lo] = log_kernel<R>(bits(u));
        return hi + (lo + u_error / u);
    }
    }

    // -----------------------------------------------------------------------
    // log, log2, log10, log1p correctement arrondies (wsl::exact ; méthode de Ziv).
    //
    // Voie rapide : log_accurate (double-double, environ 2^-80 en absolu et 2^-72 en relatif
    // près de 1, d'après son analyse) ; la borne retenue est seize fois plus large : 2^-66 en
    // relatif plus 2^-76 en absolu (près de 1, le terme absolu fait échouer le test : voie
    // précise). log1p sous 2^-8 : Taylor, coefficients 1/(k+1) en double-double, ordres >= 4 en
    // double (ε ≤ 2^-84, retenue 2^-78).
    // -----------------------------------------------------------------------
    namespace detail
    {
        template <reproducibility_mode R>
        constexpr bool log_decided(double h, double l, double absolute) noexcept
        {
            double const d = mul<R>(h < 0 ? -h : h, 0x1p-66) + absolute;
            return h + (l - d) == h && h + (l + d) == h;
        }

        // (h, l) · (c_hi + c_lo) en double-double.
        template <reproducibility_mode R>
        constexpr double_double times_dd(double h, double l, double c_hi, double c_lo) noexcept
        {
            auto const [p, p_error] = two_product(h, c_hi);
            auto const [hh, ll] = fast_two_sum(p, p_error + (mul<R>(h, c_lo) + mul<R>(l, c_hi)));
            return {hh, ll};
        }

        template <reproducibility_mode R>
        constexpr double log_exact(double x) noexcept
        {
            std::uint64_t ix = 0;
            double special = 0;
            if (log_special_case(x, ix, special))
                return special;
            if (x == 1.0)
                return 0.0;
            auto const [h, l] = log_accurate<R>(ix);
            if (log_decided<R>(h, l, 0x1p-76))
                return h;
            return from_bits(accurate::log_e<binary64>(x));
        }

        template <reproducibility_mode R>
        constexpr double log2_exact(double x) noexcept
        {
            std::uint64_t ix = 0;
            double special = 0;
            if (log_special_case(x, ix, special))
                return special;
            if (x == 1.0)
                return 0.0;
            auto const [h0, l0] = log_accurate<R>(ix);
            auto const [h, l] = times_dd<R>(h0, l0, inv_ln2_hi, inv_ln2_lo);
            if (log_decided<R>(h, l, 0x1p-75))
                return h;
            return from_bits(accurate::log2<binary64>(x));
        }

        template <reproducibility_mode R>
        constexpr double log10_exact(double x) noexcept
        {
            std::uint64_t ix = 0;
            double special = 0;
            if (log_special_case(x, ix, special))
                return special;
            if (x == 1.0)
                return 0.0;
            auto const [h0, l0] = log_accurate<R>(ix);
            auto const [h, l] = times_dd<R>(h0, l0, inv_ln10_hi, inv_ln10_lo);
            if (log_decided<R>(h, l, 0x1p-76))
                return h;
            return from_bits(accurate::log10<binary64>(x));
        }

        template <reproducibility_mode R>
        constexpr double log1p_exact(double x) noexcept
        {
            if (!(x == x))
                return opaque(x + x);
            if (x == 0)
                return x;                                           // garde le signe de −0
            if (x < -1.0)
                return quiet_nan;
            if (x == -1.0)
                return -infinity;
            if (x == infinity)
                return x;
            double const a = x < 0 ? -x : x;
            if (a < 0x1p-54)
                return x;                                           // x − x²/2 s'arrondit à x
            double h = 0, l = 0;
            if (a < 0x1p-8)
            {
                // log(1 + x) = x Σ y^k/(k+1), y = −x : k ≤ 3 en double-double (Horner), 4 ≤ k ≤ 11 en
                // double (ils pèsent moins de 2^-34 : erreur < 2^-85 ; reste < 2^-100) ; ε ≤ 2^-84,
                // retenue 2^-78. Au-delà de 2^-8, la voie générale décide (son terme absolu 2^-76
                // y pèse au plus 2^-68).
                constexpr double c[][2] = {{0x1.0000000000000p+0, 0.0}, {0x1.0000000000000p-1, 0.0},
                                           {0x1.5555555555555p-2, 0x1.5555555555555p-56}, {0x1.0000000000000p-2, 0.0},
                                           {0x1.999999999999ap-3, -0x1.999999999999ap-57},
                                           {0x1.5555555555555p-3, 0x1.5555555555555p-57},
                                           {0x1.2492492492492p-3, 0x1.2492492492492p-57}, {0x1.0000000000000p-3, 0.0},
                                           {0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71cp-58},
                                           {0x1.999999999999ap-4, -0x1.999999999999ap-58},
                                           {0x1.745d1745d1746p-4, -0x1.745d1745d1746p-59},
                                           {0x1.5555555555555p-4, 0x1.5555555555555p-58}};
                double const y = -x;
                double t = c[11][0];
                for (int k = 10; k >= 4; --k)
                    t = c[k][0] + mul<R>(y, t);
                double s_hi = t, s_lo = 0.0;
                for (int k = 3; k >= 0; --k)
                    horner_step_dd<R>(y, c[k][0], c[k][1], s_hi, s_lo);
                auto const [p, p_error] = two_product(x, s_hi);     // |x| >= 2^-54 : exact
                auto const [hh, ll] = fast_two_sum(p, p_error + mul<R>(x, s_lo));
                h = hh;
                l = ll;
                if (rounding_decided<R>(h, l, 0x1p-78))
                    return h;
                return from_bits(accurate::log1p<binary64>(x));
            }
            auto const [u, u_error] = two_sum(1.0, x);              // u >= 0,5 : normal
            auto const [h0, l0] = log_accurate<R>(bits(u));
            auto const [hh, ll] = fast_two_sum(h0, l0 + u_error / u);
            if (log_decided<R>(hh, ll, 0x1p-76))
                return hh;
            return from_bits(accurate::log1p<binary64>(x));
        }

        template <reproducibility_mode R>
        constexpr float log_exact_float(float x) noexcept
        {
            double const d = log_exact<R>(static_cast<double>(x));
            if (!float_midpoint(d))
                return static_cast<float>(d);
            return std::bit_cast<float>(static_cast<std::uint32_t>(accurate::log_e<binary32>(static_cast<double>(x))));
        }
#define WSL_EF_EXACT_FLOAT_LOG(name)                                                                           \
        template <reproducibility_mode R>                                                                      \
        constexpr float name##_exact_float(float x) noexcept                                                   \
        {                                                                                                      \
            double const d = name##_exact<R>(static_cast<double>(x));                                          \
            if (!float_midpoint(d))                                                                            \
                return static_cast<float>(d);                                                                  \
            return std::bit_cast<float>(static_cast<std::uint32_t>(accurate::name<binary32>(static_cast<double>(x)))); \
        }
        WSL_EF_EXACT_FLOAT_LOG(log2)
        WSL_EF_EXACT_FLOAT_LOG(log10)
        WSL_EF_EXACT_FLOAT_LOG(log1p)
#undef WSL_EF_EXACT_FLOAT_LOG
    }

    // -----------------------------------------------------------------------
    // pow
    //
    // x^y = exp(y log x). Une erreur relative ε sur log x devient une erreur
    // absolue |y log x| ε, jusqu'à 709 ε, dans l'exposant : log x est donc
    // calculé en double-double à 2^-72 près (log_accurate), y log x en
    // double-double (produit de Dekker), et exp prend un argument double-double.
    // Cas à part ceux de l'Annexe F de C : pow(x, ±0) = 1 et pow(1, y) = 1 même
    // pour NaN ; base nulle ou infinie selon le signe et la parité de y ; base
    // négative : NaN si y n'est pas entier, signe négatif si y est impair.
    // -----------------------------------------------------------------------
    namespace detail
    {
    // Cas à part de pow (rendus dans result), sinon ax = |x| > 0 fini ≠ 1, y fini,
    // 2^-64 <= |y| <= 2^64, et le signe du résultat.
    template <reproducibility_mode R>
    constexpr bool pow_special(double x, double y, double& result, bool& negative_result) noexcept
    {
        using namespace detail;

        if (y == 0 || x == 1)
        {
            result = 1.0;
            return true;
        }
        if (!(x == x) || !(y == y))
        {
            result = x + y;                                         // NaN
            return true;
        }

        bool const x_negative = (bits(x) >> 63) != 0;
        double const ax = x_negative ? -x : x;

        if (y == infinity || y == -infinity)
        {
            if (ax == 1)
                result = 1.0;                                       // pow(−1, ±∞)
            else
                result = ((ax < 1) == (y > 0)) ? 0.0 : infinity;
            return true;
        }

        auto const [y_integer, y_odd] = classify_integer(y);
        negative_result = x_negative && y_odd;
        auto const with_sign = [negative_result](double v) { return negative_result ? -v : v; };

        if (x == 0)
        {
            result = with_sign(y < 0 ? infinity : 0.0);
            return true;
        }
        if (ax == infinity)
        {
            result = with_sign(y < 0 ? 0.0 : infinity);
            return true;
        }
        if (x_negative && !y_integer)
        {
            result = quiet_nan;
            return true;
        }

        // Désormais ax > 0 fini, y fini non nul.
        if (ax == 1)
        {
            result = with_sign(1.0);                                // pow(−1, y entier)
            return true;
        }
        double const ay = y < 0 ? -y : y;
        if (ay < 0x1p-64)                                           // |y log x| < 2^-54 : 1 + ε s'arrondit à 1
        {
            result = 1.0;                                           // (x > 0 ici : y non entier)
            return true;
        }
        if (ay > 0x1p64)                                            // |y log x| > 2^11 : 0 ou ∞
        {
            result = with_sign(((ax > 1) == (y > 0)) ? infinity : 0.0);
            return true;
        }
        return false;
    }

    // y log |x| en double-double (a_hi, a_lo), |x| > 0 fini.
    template <reproducibility_mode R>
    constexpr double_double pow_exponent(double ax, double y) noexcept
    {
        std::uint64_t ix = bits(ax);
        if (ax < 0x1p-1022)
            ix = bits(ax * 0x1p52) - (std::uint64_t{52} << 52);      // sous-normal
        auto const [l_hi, l_lo] = log_accurate<R>(ix);

        auto const [a_hi0, a_error] = two_product(y, l_hi);
        double const a_lo0 = a_error + mul<R>(y, l_lo);
        double const a_hi = a_hi0 + a_lo0;
        return {a_hi, (a_hi0 - a_hi) + a_lo0};                      // Fast2Sum
    }

    template <reproducibility_mode R>
    constexpr double pow(double x, double y) noexcept
    {
        using namespace detail;

        double special = 0;
        bool negative_result = false;
        if (pow_special<R>(x, y, special, negative_result))
            return special;
        auto const with_sign = [negative_result](double v) { return negative_result ? -v : v; };
        auto const [a_hi, a_lo] = pow_exponent<R>(x < 0 ? -x : x, y);

        if (a_hi > 710.0)
            return with_sign(infinity);
        if (a_hi < -746.0)
            return with_sign(0.0);
        auto const [k, r_hi, r_lo] = reduce_exp<R>(a_hi);
        return with_sign(exp_finish_dd<R>(k, r_hi, r_lo + a_lo));
    }

    // pow correctement arrondie (wsl::exact). Voie rapide : a = y log x en double-double. Erreur de
    // log_accurate : environ 2^-72 |log x| + 2^-80 d'après son analyse, et au plus 2^-72,1 en
    // relatif et 2^-80,7 en absolu mesurés (300 000 points : bords de la table, voisinage de 1,
    // sous-normaux ; avec et sans fma) ; borne retenue huit fois plus large, 2^-69 |log x| + 2^-77,
    // d'où 2^-69 |a| + 2^-77 |y| sur a (les arrondis du produit, < 2^-104 |a|, y sont compris) ;
    // exp(a) en double-double (2^-64, voie rapide de exp), a_lo replié dans la réduction :
    // ε = 2^-64 + 2^-68 |a| + 2^-76 |y| (marge 2 de plus). Si le test d'arrondi échoue :
    // milieu exact (accurate::pow_midpoint, arrondi au pair), sinon voie précise (Ziv).
    template <reproducibility_mode R>
    constexpr double pow_exact(double x, double y) noexcept
    {
        double special = 0;
        bool negative_result = false;
        if (pow_special<R>(x, y, special, negative_result))
            return special;
        auto const with_sign = [negative_result](double v) { return negative_result ? -v : v; };
        double const ax = x < 0 ? -x : x;
        auto const [a_hi, a_lo] = pow_exponent<R>(ax, y);

        if (a_hi > 710.0)
            return with_sign(infinity);
        if (a_hi < -746.0)
            return with_sign(0.0);
        double const epsilon = (0x1p-64 + mul<R>(a_hi < 0 ? -a_hi : a_hi, 0x1p-68)) + mul<R>(y < 0 ? -y : y, 0x1p-76);
        if (epsilon < 0x1p-54)
        {
            auto const [k, r_hi, r_lo] = reduce_exp<R>(a_hi);
            auto const [rh, rl] = two_sum(r_hi, r_lo + a_lo);
            double h = 0, l = 0;
            if (exp_double_double<R>(k, rh, rl, h, l) && rounding_decided<R>(h, l, epsilon))
                return with_sign(scale_normal<R>(h, exp_exponent(k)));
        }
        if (auto const d = accurate::pow_midpoint<binary64>(ax, y); d.decided)
            return with_sign(from_bits(d.bits));
        return with_sign(from_bits(accurate::pow<binary64>(ax, y)));
    }

    // float approché : calcul en double, puis un seul arrondi vers float. L'erreur du double
    // (< 0,51 ulp double, soit < 2^-29 ulp float) ne change l'arrondi que si la valeur exacte est à
    // moins de 2^-29 ulp d'un milieu de deux floats : le résultat est presque toujours l'arrondi
    // correct, et toujours à moins de 0,5 + 2^-28 ulp. to_float : la conversion (+∞ au-delà de
    // FLT_MAX + ulp/2).
    constexpr float to_float(double y) noexcept
    {
        if (y >= 0x1.ffffffp+127)                               // ≥ FLT_MAX + ulp/2 : +∞
            return static_cast<float>(infinity);
        return static_cast<float>(y);
    }

    // float : l'arrondi correct en double, puis vers float ; si ce double est un milieu de deux
    // floats, il est la valeur exacte (milieu exact : arrondi au pair par la conversion) ou un
    // double arrondi : voie précise en float.
    template <reproducibility_mode R>
    constexpr float pow_exact_float(float x, float y) noexcept
    {
        double const d = pow_exact<R>(x, y);
        if (!float_midpoint(d))
            return to_float(d);
        double const ax = x < 0 ? -static_cast<double>(x) : static_cast<double>(x);
        if (accurate::pow_midpoint<binary32>(ax, y).decided)
            return to_float(d);
        float const v = std::bit_cast<float>(static_cast<std::uint32_t>(accurate::pow<binary32>(ax, y)));
        return d < 0 ? -v : v;
    }
    }

    // exp, exp2, expm1 dans le mode des étiquettes (design/interfaces.md, décisions 24 à 27,
    // 41) : déterministe par défaut, wsl::portable sur demande ; approché par défaut (erreur
    // < 0,51 ulp), wsl::exact : correctement arrondies (le même résultat dans les deux modes).
    WSL_EF_UNARY_EXACT(exp, detail::to_float)
    WSL_EF_UNARY_EXACT(exp2, detail::to_float)
    WSL_EF_UNARY_EXACT(expm1, detail::to_float)
    WSL_EF_UNARY_EXACT(log, static_cast<float>)
    WSL_EF_UNARY_EXACT(log2, static_cast<float>)
    WSL_EF_UNARY_EXACT(log10, static_cast<float>)
    WSL_EF_UNARY_EXACT(log1p, static_cast<float>)
    WSL_EF_BINARY_EXACT(pow, detail::to_float)

    // long double n'a pas la même taille partout (64, 80 ou 128 bits) : aucun
    // résultat bit-exact n'est possible.
    long double exp(long double) = delete;
    long double exp2(long double) = delete;
    long double expm1(long double) = delete;
    long double log(long double) = delete;
    long double log2(long double) = delete;
    long double log10(long double) = delete;
    long double log1p(long double) = delete;
    long double pow(long double, long double) = delete;
}
