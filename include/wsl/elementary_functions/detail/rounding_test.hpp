#pragma once

// Test d'arrondi de la voie rapide (méthode de Ziv), et repérage du seul cas de double arrondi
// d'un double correctement arrondi vers float.

#include <wsl/floating_point_arithmetic/detail/primitives.hpp>
#include <wsl/modes.hpp>

#include <bit>
#include <cstdint>

namespace wsl::inline WSL_DEFAULTS::elementary_functions::detail
{
    using namespace floating_point_arithmetic::detail;

        // h + l arrondi correctement, si (h, l) à ε près relativement le décide.
        template <reproducibility_mode R>
        constexpr bool rounding_decided(double h, double l, double epsilon) noexcept
        {
            double const d = mul<R>(h < 0 ? -h : h, epsilon);
            return h + (l - d) == h && h + (l + d) == h;
        }

        // float : l'arrondi correct en double, puis vers float ; un seul cas de double arrondi
        // possible, quand ce double est exactement un milieu de deux floats (un milieu plus
        // proche de la valeur que le double serait lui-même un double) : voie précise en float.
        constexpr bool float_midpoint(double d) noexcept
        {
            float const f = static_cast<float>(d);
            if (static_cast<double>(f) == d || !(d == d) || d - d != 0)
                return false;
            std::uint32_t const fb = std::bit_cast<std::uint32_t>(f);
            bool const toward_larger_magnitude = (d < 0) == (static_cast<double>(f) < d);   // d au-delà de f
            float const g = std::bit_cast<float>(toward_larger_magnitude ? fb + 1 : fb - 1);
            return (static_cast<double>(f) + static_cast<double>(g)) * 0.5 == d;
        }

}
