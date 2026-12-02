#pragma once

// Les constantes mathématiques (design/interfaces.md, décisions 70 et 74) : celles de <numbers>,
// sous les mêmes noms, dans wsl::numbers. Chacune est une constante exacte, évaluée dans le type
// qu'elle rencontre (<wsl/number/constant>) : son arrondi correct en float et en double ; aucune
// valeur dans rational ni dans un type entier (elles sont irrationnelles, refus à la compilation) ;
// real et interval les représenteront (#106, #108). pi_v<T> nomme le type.
//
//   using wsl::numbers::pi;
//   double a = 2 * pi * r;               // r double : comme std::numbers
//   float f = pi;                        // l'arrondi correct de π dans float
//   constexpr double tau = 2 * pi;
//   wsl::numbers::pi_v<double>;          // le type nommé
//
// En double, une expression est évaluée opération par opération : 2 * pi / 3 n'est pas l'arrondi
// correct de 2π/3 ; inv_pi, sqrt2… sont les arrondis corrects de 1/π, √2…

#include <wsl/number.hpp>

#include <numbers>

namespace wsl::numbers
{
    namespace constants
    {
        // Les arrondis corrects (ceux de <numbers>) et le côté où ils tombent (sous la valeur exacte
        // ou au-dessus ; relevé avec mpmath à 400 bits), pour l'encadrement le plus serré d'interval.
#define WSL_NAMED_CONSTANT(name, double_side, float_side)                                                              \
        struct name##_tag                                                                                              \
        {                                                                                                              \
            static constexpr double as_double = std::numbers::name##_v<double>;                                        \
            static constexpr float as_float = std::numbers::name##_v<float>;                                           \
            static constexpr bool double_below = double_side;                                                          \
            static constexpr bool float_below = float_side;                                                            \
            static constexpr auto id = wsl::detail::numbers::constant_id::name;                                       \
        };
        WSL_NAMED_CONSTANT(e, true, true)
        WSL_NAMED_CONSTANT(log2e, true, true)
        WSL_NAMED_CONSTANT(log10e, true, false)
        WSL_NAMED_CONSTANT(pi, true, false)
        WSL_NAMED_CONSTANT(inv_pi, false, true)
        WSL_NAMED_CONSTANT(inv_sqrtpi, true, false)
        WSL_NAMED_CONSTANT(ln2, true, false)
        WSL_NAMED_CONSTANT(ln10, false, false)
        WSL_NAMED_CONSTANT(sqrt2, false, true)
        WSL_NAMED_CONSTANT(sqrt3, true, true)
        WSL_NAMED_CONSTANT(inv_sqrt3, true, true)
        WSL_NAMED_CONSTANT(egamma, false, false)
        WSL_NAMED_CONSTANT(phi, false, false)
#undef WSL_NAMED_CONSTANT
    }

#define WSL_NAMED_CONSTANT(name)                                                                                       \
    inline constexpr detail::numbers::named<constants::name##_tag> name{};                                             \
    template <number T>                                                                                                \
    inline constexpr T name##_v = detail::numbers::evaluate<T>(name);                                                  \
    template <number T>                                                                                                \
        requires std::same_as<T, real>                                                                                 \
    inline T const name##_v<T> = detail::numbers::evaluate<T>(name);
    WSL_NAMED_CONSTANT(e)
    WSL_NAMED_CONSTANT(log2e)
    WSL_NAMED_CONSTANT(log10e)
    WSL_NAMED_CONSTANT(pi)
    WSL_NAMED_CONSTANT(inv_pi)
    WSL_NAMED_CONSTANT(inv_sqrtpi)
    WSL_NAMED_CONSTANT(ln2)
    WSL_NAMED_CONSTANT(ln10)
    WSL_NAMED_CONSTANT(sqrt2)
    WSL_NAMED_CONSTANT(sqrt3)
    WSL_NAMED_CONSTANT(inv_sqrt3)
    WSL_NAMED_CONSTANT(egamma)
    WSL_NAMED_CONSTANT(phi)
#undef WSL_NAMED_CONSTANT
}
