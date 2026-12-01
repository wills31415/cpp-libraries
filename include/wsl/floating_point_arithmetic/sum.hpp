#pragma once

// Somme correctement arrondie d'une suite de flottants (design/interfaces.md, décisions 52 et 66) :
// la somme exacte, arrondie une seule fois dans la direction demandée, indépendante de l'ordre des
// termes. Accumulateur long de Kulisch (petit superaccumulateur de Neal) ; au-delà de 16384 termes
// d'une suite de taille connue, le grand superaccumulateur, deux fois plus rapide, mêmes bits.
//
//   std::vector<double> v{1e100, 1.0, -1e100};
//   fpa::sum(v);                          // 1 (une somme flottante naïve donne 0)
//   fpa::sum(v, fpa::toward_negative);
//
// Valeurs spéciales comme IEEE 754 : un NaN, ou +∞ et −∞ ensemble, donnent NaN ; un infini
// l'emporte sur tout terme fini ; une somme vide vaut +0.

#include <wsl/floating_point_arithmetic/detail/long_accumulator.hpp>
#include <wsl/floating_point_arithmetic/rounding.hpp>

#include <cstddef>
#include <memory>
#include <ranges>
#include <type_traits>

namespace wsl::floating_point_arithmetic
{
    template <std::ranges::input_range R, rounding_direction D = to_nearest_t>
        requires binary_format<std::remove_cvref_t<std::ranges::range_value_t<R>>>
    constexpr auto sum(R&& terms, D = {})
    {
        using T = std::remove_cvref_t<std::ranges::range_value_t<R>>;
        using namespace detail::format;
        detail::long_accumulator s;
        bool finite_terms = true, all_positive_zero = true;
        auto const note = [&](T x) {
            finite_terms = finite_terms && is_finite(x);
            all_positive_zero = all_positive_zero && x == 0 && !sign_bit(x);
        };
        if constexpr (std::ranges::sized_range<R>)
        {
            if (!std::is_constant_evaluated() && std::ranges::size(terms) >= 16384)
            {
                auto const large = std::make_unique<detail::large_long_accumulator>();
                for (T x : terms)
                {
                    note(x);
                    large->add(static_cast<double>(x));
                }
                s = large->merged();
            }
            else
                for (T x : terms)
                {
                    note(x);
                    s.add(static_cast<double>(x));
                }
        }
        else
            for (T x : terms)
            {
                note(x);
                s.add(static_cast<double>(x));
            }
        T const r = s.template rounded<T>();
        if constexpr (std::is_same_v<D, to_nearest_t>)
            return r;
        else
        {
            if (!finite_terms)
                return r;
            if (!is_finite(r))
                return directed<D>(r, -sign(r));
            s.add(-static_cast<double>(r));
            int const gap = s.sign();
            if (r == 0 && gap == 0)
            {
                // Somme exactement nulle : −0 vers −∞, sauf si tous les termes sont +0 ; les règles
                // de l'accumulateur sinon (−0 si tous les termes sont −0).
                if constexpr (std::is_same_v<D, toward_negative_t>)
                    return all_positive_zero ? T(0) : -T(0);
                return r;
            }
            return directed<D>(r, gap);
        }
    }
}
