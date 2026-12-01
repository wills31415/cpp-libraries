#pragma once

// Transformations exactes (« error-free transformations ») : le résultat arrondi d'une opération
// et son erreur, tous deux flottants, dont la somme est exactement le résultat mathématique
// (design/interfaces.md, décision 66 ; Muller et al., Handbook of Floating-Point Arithmetic,
// 2018, §4.3 et §4.4).
//
//   auto [s, e] = fpa::two_sum(a, b);       // a + b = s + e exactement (Knuth)
//   auto [p, f] = fpa::two_product(a, b);   // a × b = p + f exactement
//   fpa::unfused_mul(a, b);                 // le produit arrondi, jamais fusionné en fma
//
// Domaine : sans débordement ; pour two_product, sans sous-normal dans l'erreur (exposants de
// a et b de somme ≥ emin + p − 1, soit −969 en double, −101 en float).

#include <wsl/floating_point_arithmetic/representation.hpp>

namespace wsl::floating_point_arithmetic
{
    // Un résultat arrondi et son erreur : rounded + error est la valeur exacte.
    template <binary_format T>
    struct rounded_with_error
    {
        T rounded;
        T error;
    };

    // a + b = rounded + error exactement, rounded = a + b arrondi au plus proche (Knuth, six
    // opérations, sans condition sur l'ordre de a et b). Exact sauf débordement.
    template <binary_format T>
    constexpr rounded_with_error<T> two_sum(T a, T b) noexcept
    {
        T const s = a + b;
        T const b_virtual = s - a;
        T const a_virtual = s - b_virtual;
        return {s, (a - a_virtual) + (b - b_virtual)};
    }

    // Même chose en trois opérations (Dekker), si |a| ≥ |b| ou a = 0 (précondition).
    template <binary_format T>
    constexpr rounded_with_error<T> fast_two_sum(T a, T b) noexcept
    {
        T const s = a + b;
        return {s, (a - s) + b};
    }

    // Le produit arrondi une seule fois : barrière contre la fusion en fma, pour un algorithme qui
    // s'appuie sur la valeur arrondie (décisions 38 et 51).
    template <binary_format T>
    constexpr T unfused_mul(T a, T b) noexcept
    {
        return detail::unfused_mul(a, b);
    }

    // a × b = rounded + error exactement, rounded = a × b arrondi au plus proche. Domaine : produit
    // fini, exposants de a et b de somme ≥ −969 (double) ou −101 (float). Avec une fma matérielle,
    // deux opérations ; sinon (et à la compilation), le produit de Dekker, les facteurs trop grands
    // pour son découpage étant d'abord mis à l'échelle par une puissance de deux exacte : mêmes
    // bits dans tous les cas.
    template <binary_format T>
    constexpr rounded_with_error<T> two_product(T a, T b) noexcept
    {
        if constexpr (std::is_same_v<T, float>)
        {
            // Le produit exact de deux float tient dans un double (48 bits) ; l'erreur aussi.
            double const exact = static_cast<double>(a) * static_cast<double>(b);
            float const p = static_cast<float>(exact);
            return {p, static_cast<float>(exact - static_cast<double>(p))};
        }
        else
        {
            // Le produit de Dekker déborde pour un facteur au-delà de 2^995 (découpage de Veltkamp) ou
            // un produit voisin du plus grand fini (produit des moitiés hautes) : le plus grand
            // facteur est d'abord ramené par 2^−64, exactement, et le résultat remis à l'échelle.
            constexpr double big = 0x1p995, down = 0x1p-64, up = 0x1p64;
            if (detail::format::is_finite(a) && detail::format::is_finite(b) && a != 0 && b != 0
                && (!(a < big && a > -big) || !(b < big && b > -big) || exponent(a) + exponent(b) > 1000))
            {
                bool const a_larger = exponent(a) >= exponent(b);
                auto const [p, e] = a_larger ? two_product(a * down, b) : two_product(a, b * down);
                return {p * up, e * up};
            }
            auto const [p, e] = detail::two_product(a, b);
            return {p, e};
        }
    }
}
