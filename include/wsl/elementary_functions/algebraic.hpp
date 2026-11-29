#pragma once

#include <wsl/modes.hpp>

// Fonctions algébriques bit-exactes : même résultat au bit près sur toute
// plateforme (voir detail/fp.hpp pour les conditions), constexpr.
//
//   sqrt     arrondi correct (celui d'IEEE 754), évaluable à la compilation
//   cbrt     erreur < 0,51 ulp ; arrondi correct sur wsl::exact
//   hypot    erreur < 0,51 ulp, sans débordement intermédiaire ; arrondi correct sur wsl::exact
//
// Cas limites ceux de <cmath> (Annexe F de C) : sqrt(±0) = ±0, sqrt(x < 0) = NaN,
// sqrt(+∞) = +∞ ; cbrt(±0) = ±0, cbrt(±∞) = ±∞ ; hypot(±∞, y) = +∞ même si y est
// NaN, hypot(x, ±0) = |x| ; NaN donne NaN.

#include <wsl/floating_point_arithmetic/detail/fixed_point.hpp>
#include <wsl/floating_point_arithmetic/detail/primitives.hpp>
#include <wsl/elementary_functions/detail/moded.hpp>
#include <wsl/elementary_functions/detail/rounding_test.hpp>

#include <concepts>
#include <bit>
#include <cstdint>
#include <limits>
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
        // Racine carrée correctement arrondie, en arithmétique entière : ne sert
        // qu'à l'évaluation constante, où l'instruction matérielle n'est pas
        // disponible. Même résultat qu'elle, puisque l'arrondi correct est unique.
        template <reproducibility_mode R = portable_t>
        constexpr double sqrt_by_integers(double x) noexcept     // x > 0 fini
        {
            std::uint64_t const b = bits(x);
            int exponent = static_cast<int>(b >> 52);
            std::uint64_t mantissa = b & 0x000fffffffffffff;
            if (exponent == 0)                                          // sous-normal : normaliser
            {
                int const shift = std::countl_zero(mantissa) - 11;
                mantissa <<= shift;
                exponent = 1 - shift;
            }
            mantissa |= 0x0010000000000000;
            int e = exponent - 1075;                                    // x = m · 2^e, m sur 53 bits
            uint128 m = mantissa;
            if (e & 1)                                                  // exposant pair
            {
                m <<= 1;
                --e;
            }
            // n = m · 2^54 dans [2^106, 2^108) : sa racine entière R a 54 bits, un
            // de plus que le résultat, pour l'arrondi.
            uint128 const n = m << 54;
            uint128 root = 0, remainder = 0;
            for (int i = 106; i >= 0; i -= 2)                           // racine chiffre par chiffre
            {
                remainder = (remainder << 2) | ((n >> i) & 3);
                uint128 const trial = (root << 2) | 1;
                root <<= 1;
                if (remainder >= trial)
                {
                    remainder -= trial;
                    root |= 1;
                }
            }
            // Arrondi au plus proche sur le bit de plus. Égalité impossible : une
            // racine de double n'est jamais à mi-chemin de deux doubles.
            std::uint64_t result = static_cast<std::uint64_t>(root >> 1) + static_cast<std::uint64_t>(root & 1);
            int result_exponent = (e - 54) / 2 + 1;                     // √(n 2^(e−54)) = R 2^((e−54)/2)
            if (result >> 53)
            {
                result >>= 1;
                ++result_exponent;
            }
            return mul<R>(static_cast<double>(result), power_of_two(result_exponent));
        }
    }

    namespace detail
    {
    template <reproducibility_mode R>
    constexpr double sqrt(double x) noexcept
    {
        if (!std::is_constant_evaluated())
            return __builtin_sqrt(x);                                   // IEEE 754 : arrondi correct
        if (!(x == x) || x == 0 || x == detail::infinity)
            return x;
        if (x < 0)
            return detail::quiet_nan;
        return detail::sqrt_by_integers<R>(x);
    }
    }

    // -----------------------------------------------------------------------
    // cbrt
    //
    // x = 2^(3q + s) z avec z dans [1, 8) : cbrt(x) = 2^q cbrt(z). Approximation
    // initiale par les bits (5 bits justes), deux itérations de Halley
    // (y ← y (y³ + 2z)/(2y³ + z), convergence cubique : 2^-45), puis un pas de
    // Newton à résidu exact (z − y³ en double-double) : 2^-89, un seul arrondi.
    // -----------------------------------------------------------------------
    namespace detail
    {
    // |x| = 2^(3q) z, z dans [1, 8) (x fini non nul) ; sous-normaux ramenés par 2^54 (exact).
    template <reproducibility_mode R>
    constexpr double cbrt_reduce(double ax, int& q) noexcept
    {
        int adjust = 0;
        if (ax < 0x1p-1022)                                             // sous-normal : × 2^54, exact
        {
            ax = mul<R>(ax, 0x1p54);
            adjust = -18;
        }
        std::uint64_t const b = bits(ax);
        int const exponent = static_cast<int>(b >> 52) - 1023;
        int const third = (exponent >= 0 ? exponent : exponent - 2) / 3;    // division par défaut
        int const s = exponent - 3 * third;                             // dans {0, 1, 2}
        q = third + adjust;
        return from_bits((b & 0x000fffffffffffff) | (static_cast<std::uint64_t>(1023 + s) << 52));
    }

    // cbrt(z), z dans [1, 8) : y après Halley, puis le pas de Newton à résidu exact (y + delta).
    struct root_step
    {
        double y, residual, delta;
    };

    template <reproducibility_mode R>
    constexpr root_step cbrt_step(double z) noexcept
    {
        double y = from_bits(bits(z) / 3 + 0x2a9f789300000000);
        for (int i = 0; i < 2; ++i)                                     // Halley
        {
            double const y3 = mul<R>(y * y, y);
            y = y * (y3 + mul<R>(2.0, z)) / (mul<R>(2.0, y3) + z);
        }

        // Pas de Newton exact : y ← y + (z − y³)/(3y²).
        auto const [a, a_error] = two_product(y, y);                    // y² exactement
        auto const [c, c_error] = two_product(a, y);
        double const residual = ((z - c) - c_error) - mul<R>(a_error, y); // z − y³, à 2^-104 z près
        return {y, residual, residual / mul<R>(3.0, a)};
    }

    // cbrt(z), z dans [1, 8), à 2^-89 près en relatif.
    template <reproducibility_mode R>
    constexpr double cbrt_kernel(double z) noexcept
    {
        auto const [y, residual, delta] = cbrt_step<R>(z);
        return y + delta;
    }

    template <reproducibility_mode R>
    constexpr double cbrt(double x) noexcept
    {
        using namespace detail;
        if (!(x == x) || x == 0 || x == infinity || x == -infinity)
            return x;
        bool const negative = x < 0;
        int q = 0;
        double const z = cbrt_reduce<R>(negative ? -x : x, q);
        double const result = mul<R>(cbrt_kernel<R>(z), power_of_two(q));   // exact
        return negative ? -result : result;
    }
    }

    // -----------------------------------------------------------------------
    // hypot
    //
    // √(a² + b²), a = max(|x|, |y|), b = min : mise à l'échelle par une puissance
    // de 2 (exacte) quand a est très grand ou très petit, a² + b² en
    // double-double, puis √ corrigée par son résidu exact : un seul arrondi.
    // -----------------------------------------------------------------------
    namespace detail
    {
    // √(a² + b²), a dans [1, 2), a 2^-54 <= b <= a (mise à l'échelle faite) : h = √s arrondie,
    // s = fl(a² + b²), puis le pas de Newton à résidu exact (h + delta).
    template <reproducibility_mode R>
    constexpr root_step hypot_step(double a, double b) noexcept
    {
        auto const [a2, a2_error] = two_product(a, a);
        auto const [b2, b2_error] = two_product(b, b);
        auto const [s, s_error] = two_sum(a2, b2);
        double const s_lo = (s_error + a2_error) + b2_error;

        double const h = detail::sqrt<R>(s);
        auto const [hh, hh_error] = two_product(h, h);
        double const residual = ((s - hh) - hh_error) + s_lo;           // s − h², à 2^-102 près
        return {h, residual, residual / mul<R>(2.0, h)};
    }

    // √(a² + b²) à 2^-100 près.
    template <reproducibility_mode R>
    constexpr double hypot_kernel(double a, double b) noexcept
    {
        auto const [h, residual, delta] = hypot_step<R>(a, b);
        return h + delta;
    }

    template <reproducibility_mode R>
    constexpr double hypot(double x, double y) noexcept
    {
        using namespace detail;
        double ax = x < 0 ? -x : x;
        double ay = y < 0 ? -y : y;
        if (ax == infinity || ay == infinity)
            return infinity;                                            // même si l'autre est NaN
        if (!(ax == ax) || !(ay == ay))
            return x + y;
        double a = ax > ay ? ax : ay;
        double b = ax > ay ? ay : ax;
        if (b == 0)
            return a;
        if (b < mul<R>(a, 0x1p-54))                                       // b²/a² < 2^-108 : √ arrondie à a
            return a;

        // a ramené dans [1, 2) par une puissance de 2 (exact ; b >= a 2^-54 reste
        // normal) : ni débordement, ni carré sous-normal dans les produits exacts.
        int const exponent = exponent_of(a);
        a = scale_by_power_of_two(a, -exponent);
        b = scale_by_power_of_two(b, -exponent);
        return scale_by_power_of_two(hypot_kernel<R>(a, b), exponent);  // un seul arrondi s'il est sous-normal
    }
    }

    // -----------------------------------------------------------------------
    // cbrt et hypot correctement arrondies (wsl::exact). Fonctions algébriques : pas de méthode
    // de Ziv à précision croissante, mais une voie rapide et une décision exacte.
    //
    // Voie rapide : la valeur en double-double (h, l), d'erreur relative bornée, et le test
    // d'arrondi des autres fonctions. cbrt : y = c(1 + e) après Halley, le pas de Newton exact
    // donne c(1 + e²(3 + 2e)/(3(1 + e)²)), soit une erreur ≤ 1,0001 e² pour |e| ≤ 2^-20 ; e est
    // lu sur le résidu (|z − y³| ≈ 3|e| z), d'où la borne ε = 2 ρ² + 2^-52 ρ + 2^-95, ρ = |z − y³|/z
    // (le terme en 2^-52 : l'arrondi de la division, celui en 2^-95 : le résidu, à 2^-104 z près).
    // hypot : h = √s arrondie, s = fl(a² + b²), erreur de Newton ≤ 2^-105, résidu à 2^-102 près,
    // division à 2^-104 : ε = 2^-95 (marge 2^5).
    //
    // Décision exacte, quand la voie rapide ne tranche pas (un appel sur 2^40 environ, et les
    // milieux exacts) : le candidat c est comparé aux milieux m de ses voisins, en virgule fixe
    // sans arrondi : m³ contre z (cbrt), m² contre a² + b² (hypot), et déplacé d'un ulp tant
    // qu'un milieu le sépare de la valeur vraie. cbrt n'atteint jamais un milieu (le cube d'un
    // milieu a un bit de poids faible impair, au delà de la précision de z) ; hypot peut
    // l'atteindre (a² + b² = m², triplets de Pythagore) : arrondi au pair. hypot sous-normal : en
    // entiers, √(A² + B²) en unités du plus petit sous-normal.
    //
    // float : l'arrondi correct en double, puis vers float ; décision exacte en float dans le seul
    // cas de double arrondi possible (le double est un milieu de deux floats). Même résultat dans
    // les deux modes (l'arrondi correct est unique).
    // -----------------------------------------------------------------------
    namespace detail
    {
    template <class T>
    using float_bits_t = std::conditional_t<std::is_same_v<T, float>, std::uint32_t, std::uint64_t>;

    // Voisin d'un flottant positif fini, vers le haut ou vers le bas.
    template <class T>
    constexpr T neighbour(T c, bool up) noexcept
    {
        auto const b = std::bit_cast<float_bits_t<T>>(c);
        return std::bit_cast<T>(static_cast<float_bits_t<T>>(up ? b + 1 : b - 1));
    }

    template <class T>
    constexpr bool is_odd(T c) noexcept
    {
        return (std::bit_cast<float_bits_t<T>>(c) & 1) != 0;
    }

    // (c + d) / 2 en virgule fixe, exact.
    template <int L>
    constexpr fixed<L> midpoint(double c, double d) noexcept
    {
        return shift_right(add(from_double<L>(c), from_double<L>(d)), 1);
    }

    // Arrondi correct de la racine k-ième de v (v > 0 exact, racine dans (lo, hi)) au format T,
    // depuis le candidat c : power(m) = m^k exact. Égalité (milieu exact) : arrondi au pair.
    template <class T, int L, class Power>
    constexpr T round_root(T c, fixed<L> const& v, T lowest, Power power) noexcept
    {
        for (;;)                                                        // valeur au-delà du milieu haut
        {
            T const up = neighbour(c, true);
            int const order = compare_magnitude(power(midpoint<L>(c, up)), v);
            if (order < 0 || (order == 0 && is_odd(c)))
                c = up;
            else
                break;
        }
        while (c > lowest)                                              // en deçà du milieu bas
        {
            T const down = neighbour(c, false);
            int const order = compare_magnitude(power(midpoint<L>(down, c)), v);
            if (order > 0 || (order == 0 && is_odd(c)))
                c = down;
            else
                break;
        }
        return c;
    }

    template <class T, reproducibility_mode R>
    constexpr T cbrt_correct(double x) noexcept
    {
        if (!(x == x) || x == 0 || x == infinity || x == -infinity)
            return static_cast<T>(x);
        bool const negative = x < 0;
        int q = 0;
        double const z = cbrt_reduce<R>(negative ? -x : x, q);
        // z < 8 au bit 2^-52 près, m dans [1, 2] au bit 2^-54 près : m³ exact sur 3 mots (F = 176).
        constexpr int L = 3;
        T const c = round_root(static_cast<T>(cbrt_kernel<R>(z)), from_double<L>(z), T{1},
                               [](fixed<L> const& m) { return multiply(multiply(m, m), m); });
        double const result = mul<R>(static_cast<double>(c), power_of_two(q));   // exact, normal
        return static_cast<T>(negative ? -result : result);
    }

    template <class T, reproducibility_mode R>
    constexpr T hypot_correct(double x, double y) noexcept
    {
        double const ax = x < 0 ? -x : x;
        double const ay = y < 0 ? -y : y;
        if (ax == infinity || ay == infinity)
            return static_cast<T>(infinity);
        if (!(ax == ax) || !(ay == ay))
            return static_cast<T>(x + y);
        double a = ax > ay ? ax : ay;
        double b = ax > ay ? ay : ax;
        if (b == 0 || b < mul<R>(a, 0x1p-54))                           // b²/a² < 2^-108 : arrondi à a
            return static_cast<T>(a);
        constexpr double tiny = std::numeric_limits<T>::denorm_min();
        if (a < static_cast<double>(std::numeric_limits<T>::min()))
        {
            // Résultat dans la plage sous-normale (ulp = tiny) : N = arrondi de √S, S = A² + B²,
            // A, B entiers (< 2^52) ; (2N ± 1)² impair contre 4S pair : jamais de milieu.
            auto const A = static_cast<std::uint64_t>(a / tiny), B = static_cast<std::uint64_t>(b / tiny);
            uint128 const S4 = 4 * (uint128{A} * A + uint128{B} * B);
            auto n = static_cast<std::uint64_t>(detail::sqrt<R>(static_cast<double>(S4 / 4)));
            while (uint128{2 * n + 1} * (2 * n + 1) < S4)
                ++n;
            while (n > 0 && uint128{2 * n - 1} * (2 * n - 1) > S4)
                --n;
            return std::bit_cast<T>(static_cast<float_bits_t<T>>(n));
        }
        int const exponent = exponent_of(a);
        a = scale_by_power_of_two(a, -exponent);                        // exacts (b >= a 2^-54)
        b = scale_by_power_of_two(b, -exponent);
        // a² + b² < 8, au bit 2^-214 près : exact sur 4 mots (F = 240), comme m² (m au bit 2^-54).
        constexpr int L = 4;
        fixed<L> const A = from_double<L>(a), B = from_double<L>(b);
        T const c = round_root(static_cast<T>(hypot_kernel<R>(a, b)), add(multiply(A, A), multiply(B, B)), T{1},
                               [](fixed<L> const& m) { return multiply(m, m); });
        return static_cast<T>(scale_by_power_of_two(static_cast<double>(c), exponent));   // exact, ou ±∞
    }

    template <reproducibility_mode R>
    constexpr double cbrt_exact(double x) noexcept
    {
        if (!(x == x) || x == 0 || x == infinity || x == -infinity)
            return x;
        bool const negative = x < 0;
        int q = 0;
        double const z = cbrt_reduce<R>(negative ? -x : x, q);
        auto const [y, residual, delta] = cbrt_step<R>(z);
        double const rho = (residual < 0 ? -residual : residual) / z;
        if (rho < 0x1p-20)
        {
            auto const [h, l] = fast_two_sum(y, delta);
            double const epsilon = (mul<R>(2.0 * rho, rho) + mul<R>(rho, 0x1p-52)) + 0x1p-95;
            if (rounding_decided<R>(h, l, epsilon))
            {
                double const result = mul<R>(h, power_of_two(q));     // exact, normal
                return negative ? -result : result;
            }
        }
        return cbrt_correct<double, R>(x);
    }

    template <reproducibility_mode R>
    constexpr float cbrt_exact_float(float x) noexcept
    {
        double const d = cbrt_exact<R>(x);
        return float_midpoint(d) ? cbrt_correct<float, R>(x) : static_cast<float>(d);
    }

    template <reproducibility_mode R>
    constexpr double hypot_exact(double x, double y) noexcept
    {
        double const ax = x < 0 ? -x : x;
        double const ay = y < 0 ? -y : y;
        double const a = ax > ay ? ax : ay;
        double const b = ax > ay ? ay : ax;
        // Voie rapide : cas généraux seulement (finis, b ≠ 0, a normal, b >= a 2^-54).
        if (a <= 0x1.fffffffffffffp1023 && a >= 0x1p-1022 && b != 0 && !(b < mul<R>(a, 0x1p-54)))
        {
            int const exponent = exponent_of(a);
            auto const [h, residual, delta] = hypot_step<R>(scale_by_power_of_two(a, -exponent),
                                                            scale_by_power_of_two(b, -exponent));
            auto const [hh, ll] = fast_two_sum(h, delta);
            if (rounding_decided<R>(hh, ll, 0x1p-95))
                return scale_by_power_of_two(hh, exponent);             // exact, ou +∞
        }
        return hypot_correct<double, R>(x, y);
    }

    template <reproducibility_mode R>
    constexpr float hypot_exact_float(float x, float y) noexcept
    {
        double const d = hypot_exact<R>(x, y);
        return float_midpoint(d) ? hypot_correct<float, R>(x, y) : static_cast<float>(d);
    }
    }

    // -----------------------------------------------------------------------
    // float : calcul en double, puis un seul arrondi vers float.
    // -----------------------------------------------------------------------
    // sqrt : arrondi correct (IEEE 754), donc exacte et identique dans les deux modes ; la
    // racine en double puis arrondie en float l'est aussi (pas de double arrondi possible).
    WSL_EF_UNARY(sqrt, static_cast<float>, true)
    WSL_EF_UNARY_EXACT(cbrt, static_cast<float>)
    WSL_EF_BINARY_EXACT(hypot, static_cast<float>)

    long double sqrt(long double) = delete;
    long double cbrt(long double) = delete;
    long double hypot(long double, long double) = delete;

}
