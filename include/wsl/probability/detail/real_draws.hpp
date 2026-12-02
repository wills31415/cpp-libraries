#pragma once

// Le tirage d'une variable comme réel exact (design/interfaces.md, décision 79 ; #111, étape 4).
// Le flux d'une variable est un SplitMix64 à compteur (décision 78) : son k-ième mot après un état s
// vaut mix(s + (k + 1) γ), une fonction pure de k. Un tirage paresseux (normale, exponentielle,
// Laplace, uniforme : offset + c V / q, ou offset + c √v V) devient le réel exact dont V lit ses
// chiffres suivants dans le flux, à la demande ; un tirage exact à valeurs entières est l'entier
// lui-même. Le réel est celui que le tirage exact en double arrondit : mêmes bits, une seule valeur
// par issue.

#include <wsl/probability/detail/real_digits.hpp>
#include <wsl/probability/detail/lazy_sum.hpp>
#include <wsl/random/engines.hpp>

#include <concepts>
#include <cstdint>
#include <optional>
#include <vector>

namespace wsl::probability::detail::real_draws
{
    inline wsl::real to_real(dyadic_value const& d)
    {
        if (d.is_zero())
            return wsl::real(0);
        wsl::integer const m = to_integer(d.m.magnitude);
        return wsl::real(d.m.negative ? -m : m) * power_of_two(d.e);
    }

    // offset + c V / q, ou offset + c √v V.
    inline wsl::real draw_value(lazy_real const& v, int size, std::uint64_t state_after, dyadic_value const& offset,
                                dyadic_value const& coefficient, double divisor, bool root, scaled const& variance)
    {
        wsl::real const V = lazy_value(v, size, state_after);
        wsl::real term = to_real(coefficient) * V;
        if (root)
            term = term * sqrt((to_real(variance.hi) + to_real(variance.lo)) * power_of_two(variance.e));
        else if (divisor != 1)
            term = term / to_real(divisor);
        return to_real(offset) + term;
    }

    // Le réel tiré par une loi dans le flux s (avancé comme par le tirage), s'il en a un : tirage
    // paresseux, ou tirage exact à valeurs entières ; sinon vide.
    template <class L>
    std::optional<wsl::real> sample(L const& law, random::engines::splitmix64& s)
    {
        using V = typename L::value_type;
        if constexpr (lazy_samplable<L, random::engines::splitmix64>)
        {
            lazy_draw const d = lazy_sample(law, s);
            return draw_value(d.v, d.v.fraction.size(), s.state(), d.offset, d.coefficient, d.divisor, d.root, d.variance);
        }
        else if constexpr (std::integral<V> && !std::same_as<V, bool>)
        {
            if constexpr (L::sampling == exactness::exact)
                return wsl::real(wsl::integer(native_sample(law, s)));
            else
                return std::nullopt;
        }
        else
            return std::nullopt;
    }

    template <class L>
    inline constexpr bool real_samplable = lazy_samplable<L, random::engines::splitmix64>
                                         || requires(L const& law, random::engines::splitmix64& s) { law.real_sample(s); }
                                         || (std::integral<typename L::value_type> && !std::same_as<typename L::value_type, bool>
                                             && L::sampling == exactness::exact);
}
