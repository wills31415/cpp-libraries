#pragma once

// Représentation des nombres flottants binaires (design/interfaces.md, décision 66 ; Muller et al.,
// Handbook of Floating-Point Arithmetic, 2018, chapitre 2). Un flottant fini non nul de précision p
// s'écrit x = ±m · 2^(e − p + 1), m entier de p bits au plus, e son exposant.
//
//   fpa::exponent(6.0);       // 2 : 2² ≤ 6 < 2³
//   fpa::ulp(1.0);            // 2⁻⁵²
//   fpa::successor(1.0);      // 1 + 2⁻⁵² : le plus petit double > 1
//   fpa::predecessor(1.0);    // 1 − 2⁻⁵³
//
// Formats : float (binary32) et double (binary64) d'IEEE 754 ; long double est exclu (sa
// précision dépend de la plateforme, décision 62).

#include <wsl/floating_point_arithmetic/detail/primitives.hpp>

#include <bit>
#include <concepts>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace wsl::floating_point_arithmetic
{
    // Les formats binaires de la bibliothèque : binary32 (float) et binary64 (double).
    template <class T>
    concept binary_format = std::same_as<T, float> || std::same_as<T, double>;

    namespace detail::format
    {
        template <class T>
        using bits_of = std::conditional_t<std::is_same_v<T, double>, std::uint64_t, std::uint32_t>;

        template <class T>
        constexpr bool sign_bit(T x) noexcept
        {
            using U = bits_of<T>;
            return (std::bit_cast<U>(x) >> (sizeof(U) * 8 - 1)) != 0;
        }

        template <class T>
        constexpr bool is_finite(T x) noexcept
        {
            return x == x && x != std::numeric_limits<T>::infinity() && x != -std::numeric_limits<T>::infinity();
        }

        // 2^k exactement, k dans [emin − p + 1, emax] (sous-normaux compris).
        template <class T>
        constexpr T two_to(int k) noexcept
        {
            using L = std::numeric_limits<T>;
            using U = bits_of<T>;
            constexpr int fraction = L::digits - 1;
            constexpr int bias = L::max_exponent - 1;
            if (k >= L::min_exponent - 1)
                return std::bit_cast<T>(static_cast<U>(static_cast<U>(k + bias) << fraction));
            return std::bit_cast<T>(static_cast<U>(U{1} << (k - (L::min_exponent - 1) + fraction)));
        }
    }

    // Exposant e de x : 2^e ≤ |x| < 2^(e+1), sous-normaux compris (comme logb). Hors domaine :
    // INT_MIN pour ±0, INT_MAX pour ±∞ et NaN.
    template <binary_format T>
    constexpr int exponent(T x) noexcept
    {
        using L = std::numeric_limits<T>;
        using U = detail::format::bits_of<T>;
        if (!detail::format::is_finite(x))
            return std::numeric_limits<int>::max();
        if (x == 0)
            return std::numeric_limits<int>::min();
        constexpr int fraction = L::digits - 1;
        constexpr int bias = L::max_exponent - 1;
        U const b = std::bit_cast<U>(x) & static_cast<U>(~(U{1} << (sizeof(U) * 8 - 1)));
        int const biased = static_cast<int>(b >> fraction);
        if (biased == 0)                                  // sous-normal : x = b · 2^(1 − bias − fraction)
            return (std::bit_width(b) - 1) - (bias - 1) - fraction;
        return biased - bias;
    }

    // Unité de dernière position (définition de Goldberg) : ulp(x) = 2^(max(e, emin) − p + 1) pour
    // x fini, e son exposant ; ulp(±0) = le plus petit sous-normal ; ulp(±∞) = +∞ ; NaN rend NaN.
    template <binary_format T>
    constexpr T ulp(T x) noexcept
    {
        using L = std::numeric_limits<T>;
        if (x != x)
            return x;
        if (!detail::format::is_finite(x))
            return L::infinity();
        constexpr int emin = L::min_exponent - 1;
        int const e = x == 0 ? emin : (exponent(x) < emin ? emin : exponent(x));
        return detail::format::two_to<T>(e - (L::digits - 1));
    }

    // Le plus petit flottant strictement plus grand que x (nextUp d'IEEE 754) : successor(±0) est
    // le plus petit sous-normal, successor(plus grand fini) = +∞, successor(+∞) = +∞,
    // successor(−∞) = −(plus grand fini) ; NaN rend NaN.
    template <binary_format T>
    constexpr T successor(T x) noexcept
    {
        using L = std::numeric_limits<T>;
        using U = detail::format::bits_of<T>;
        if (x != x || x == L::infinity())
            return x;
        if (x == 0)
            return L::denorm_min();
        U const b = std::bit_cast<U>(x);
        return std::bit_cast<T>(static_cast<U>(x > 0 ? b + 1 : b - 1));
    }

    // Le plus grand flottant strictement plus petit que x (nextDown) : −successor(−x).
    template <binary_format T>
    constexpr T predecessor(T x) noexcept
    {
        return -successor(-x);
    }
}
