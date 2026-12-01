#pragma once

// Arrondis dirigés d'IEEE 754, sans toucher au mode d'arrondi du processeur (design/interfaces.md,
// décisions 61 et 66) : l'opération est calculée au plus proche, le signe de son erreur exacte
// (transformation exacte, ou accumulateur long près des sous-normaux) dit de quel côté le résultat
// est tombé, et l'on passe au flottant voisin s'il le faut. Le résultat est celui qu'IEEE 754 impose
// dans le mode demandé : unique, mêmes bits partout, évaluable à la compilation.
//
//   fpa::add(a, b, fpa::toward_positive);        // a + b arrondi vers +∞
//   fpa::multiply(a, b, fpa::toward_negative);   // a × b arrondi vers −∞
//   fpa::sqrt(x, fpa::toward_zero);
//   fpa::round<float>(x, fpa::toward_positive);  // un double arrondi vers +∞ dans float
//
// Directions : to_nearest (au plus proche, pair en cas d'égalité : le défaut), toward_zero,
// toward_positive, toward_negative. Valeurs spéciales comme IEEE 754 (un résultat exact, infini ou
// NaN, est le même dans toutes les directions ; un débordement arrondi vers zéro donne le plus
// grand fini ; une somme exactement nulle de termes de signes opposés est −0 vers −∞, +0 sinon).

#include <wsl/floating_point_arithmetic/detail/long_accumulator.hpp>
#include <wsl/floating_point_arithmetic/error_free.hpp>
#include <wsl/floating_point_arithmetic/representation.hpp>

#include <concepts>
#include <limits>
#include <type_traits>

namespace wsl::floating_point_arithmetic
{
    struct to_nearest_t
    {
    };
    struct toward_zero_t
    {
    };
    struct toward_positive_t
    {
    };
    struct toward_negative_t
    {
    };
    inline constexpr to_nearest_t to_nearest{};
    inline constexpr toward_zero_t toward_zero{};
    inline constexpr toward_positive_t toward_positive{};
    inline constexpr toward_negative_t toward_negative{};

    template <class D>
    concept rounding_direction = std::same_as<D, to_nearest_t> || std::same_as<D, toward_zero_t>
                              || std::same_as<D, toward_positive_t> || std::same_as<D, toward_negative_t>;

    namespace detail::format
    {
        template <class T>
        constexpr int sign(T x) noexcept
        {
            return (x > 0) - (x < 0);
        }

        // Le résultat dans la direction D, à partir de l'arrondi au plus proche r et du signe de
        // (valeur exacte − r). Un r infini venu d'un débordement a un écart de signe opposé.
        template <class D, class T>
        constexpr T directed(T r, int gap) noexcept
        {
            if constexpr (std::is_same_v<D, toward_positive_t>)
                return gap > 0 ? successor(r) : r;
            else if constexpr (std::is_same_v<D, toward_negative_t>)
                return gap < 0 ? predecessor(r) : r;
            else if constexpr (std::is_same_v<D, toward_zero_t>)
                return r > 0 && gap < 0 ? predecessor(r) : r < 0 && gap > 0 ? successor(r) : r;
            else
                return r;
        }

        // Écart d'un double r à la valeur exacte a × b (r = a × b arrondi au plus proche, fini).
        constexpr int product_gap(double a, double b, double r) noexcept
        {
            if (r != 0 && exponent(a) + exponent(b) >= -969)
                return sign(floating_point_arithmetic::two_product(a, b).error);
            long_accumulator s;
            s.add_product(a, b);
            s.add(-r);
            return s.sign();
        }

        // Écart de q à n / d : signe de n − q d, fois celui de d.
        constexpr int quotient_gap(double n, double d, double q) noexcept
        {
            if (q != 0 && exponent(q) + exponent(d) >= -969)
            {
                auto const [p, e] = floating_point_arithmetic::two_product(q, d);
                if (is_finite(p))
                    return sign((n - p) - e) * sign(d);    // n − p exact (Sterbenz)
            }
            long_accumulator s;
            s.add(n);
            s.add_product(-q, d);
            return s.sign() * sign(d);
        }
    }

    // a + b dans la direction D.
    template <binary_format T, rounding_direction D = to_nearest_t>
    constexpr T add(T a, T b, D = {}) noexcept
    {
        T const r = a + b;
        if constexpr (std::is_same_v<D, to_nearest_t>)
            return r;
        else
        {
            using namespace detail::format;
            if (!is_finite(a) || !is_finite(b))
                return r;
            if (!is_finite(r))
                return directed<D>(r, -sign(r));
            int const gap = sign(two_sum(a, b).error);
            if (r == 0 && gap == 0)
            {
                // Somme exactement nulle : −0 vers −∞, sauf (+0) + (+0) ; −0 partout pour (−0) + (−0).
                if constexpr (std::is_same_v<D, toward_negative_t>)
                    return a == 0 && b == 0 && !sign_bit(a) && !sign_bit(b) ? T(0) : -T(0);
                return r;
            }
            return directed<D>(r, gap);
        }
    }

    // a − b dans la direction D : a + (−b), la négation étant exacte.
    template <binary_format T, rounding_direction D = to_nearest_t>
    constexpr T subtract(T a, T b, D d = {}) noexcept
    {
        return add(a, -b, d);
    }

    // a × b dans la direction D.
    template <binary_format T, rounding_direction D = to_nearest_t>
    constexpr T multiply(T a, T b, D = {}) noexcept
    {
        T const r = detail::unfused_mul(a, b);
        if constexpr (std::is_same_v<D, to_nearest_t>)
            return r;
        else
        {
            using namespace detail::format;
            if (!is_finite(a) || !is_finite(b) || a == 0 || b == 0)
                return r;                                   // exact : zéro, infini ou NaN
            if (!is_finite(r))
                return directed<D>(r, -sign(r));
            if constexpr (std::is_same_v<T, float>)
            {
                double const exact = static_cast<double>(a) * static_cast<double>(b);   // exact
                return directed<D>(r, sign(exact - static_cast<double>(r)));
            }
            else
                return directed<D>(r, product_gap(a, b, r));
        }
    }

    // a / b dans la direction D.
    template <binary_format T, rounding_direction D = to_nearest_t>
    constexpr T divide(T a, T b, D = {}) noexcept
    {
        T const r = a / b;
        if constexpr (std::is_same_v<D, to_nearest_t>)
            return r;
        else
        {
            using namespace detail::format;
            if (!is_finite(a) || !is_finite(b) || a == 0 || b == 0)
                return r;
            if (!is_finite(r))
                return directed<D>(r, -sign(r));
            if constexpr (std::is_same_v<T, float>)
            {
                double const back = static_cast<double>(r) * static_cast<double>(b);    // exact
                return directed<D>(r, sign(static_cast<double>(a) - back) * sign(b));
            }
            else
                return directed<D>(r, quotient_gap(a, b, r));
        }
    }

    // √x dans la direction D (√(−0) = −0, √x < 0 : NaN, comme IEEE 754).
    template <binary_format T, rounding_direction D = to_nearest_t>
    constexpr T sqrt(T x, D = {}) noexcept
    {
        // En float, la racine en double puis arrondie est la racine correctement arrondie : le
        // double arrondi est sans effet pour la racine carrée (53 ≥ 2 × 24 + 2, Figueroa).
        T const r = static_cast<T>(detail::sqrt(static_cast<double>(x)));
        if constexpr (std::is_same_v<D, to_nearest_t>)
            return r;
        else
        {
            using namespace detail::format;
            if (!is_finite(x) || !(x > 0))
                return r;
            if constexpr (std::is_same_v<T, float>)
            {
                double const square = static_cast<double>(r) * static_cast<double>(r);   // exact
                return directed<D>(r, sign(static_cast<double>(x) - square));
            }
            else
            {
                // Écart de r à √x : signe de x − r².
                if (2 * exponent(r) >= -969)
                {
                    auto const [p, e] = floating_point_arithmetic::two_product(r, r);
                    if (is_finite(p))
                        return directed<D>(r, sign((x - p) - e));   // x − p exact (Sterbenz)
                }
                detail::long_accumulator s;
                s.add(x);
                s.add_product(-r, r);
                return directed<D>(r, s.sign());
            }
        }
    }

    // x arrondi dans le format T, dans la direction D (un double vers float ; vers un format au moins
    // aussi précis, la conversion est exacte).
    template <binary_format T, binary_format S, rounding_direction D = to_nearest_t>
    constexpr T round(S x, D = {}) noexcept
    {
        T const r = static_cast<T>(x);
        if constexpr (std::is_same_v<D, to_nearest_t> || std::numeric_limits<T>::digits >= std::numeric_limits<S>::digits)
            return r;
        else
        {
            using namespace detail::format;
            if (!is_finite(x))
                return r;
            if (!is_finite(r))
                return directed<D>(r, -sign(r));
            return directed<D>(r, sign(x - static_cast<S>(r)));   // exact (Sterbenz), ou x si r = 0
        }
    }
}
