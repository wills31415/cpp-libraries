#pragma once

// Les fonctions spéciales sur les nombres rigoureux (design/interfaces.md, décisions 61, 65 et 76 ;
// #125) : erf, erfc, erf_inv, lgamma, tgamma.
//
//   - wsl::real : le réel f(x), en précision arbitraire (séries à reste majoré, Stirling et nombres
//     de Bernoulli exacts), lu d'un seul arrondi ; pôles de Γ : std::domain_error à la lecture.
//     Sur wsl::integer et wsl::rational, le résultat est un wsl::real.
//   - wsl::certified<F> : l'encadrement de f sur tout l'encadrement de x, calculé par wsl::real en
//     arithmétique de boules (il faut inclure <wsl/numbers/real>) ; un pôle peut-être atteint :
//     wsl::undecidable.
//
//   sf::erf(wsl::real(1));  sf::tgamma(wsl::rational(1, 2));  sf::lgamma(wsl::certified<double>(10));
//
// Écrites contre l'interface publique des nombres, sans les inclure (décision 74). Pas encore :
// digamma, erfc_inv, fonctions incomplètes, Bessel.

#include <wsl/number.hpp>

#include <concepts>
#include <type_traits>

namespace wsl::special_functions
{
    namespace detail::rigorous
    {
        template <class R>
        concept real_number = wsl::detail::numbers::is_real<R>;
        template <class Q>
        concept exact_number = std::same_as<std::remove_cvref_t<Q>, wsl::integer> || std::same_as<std::remove_cvref_t<Q>, wsl::rational>;
        template <class C>
        concept certified_number = wsl::detail::numbers::is_certified<std::remove_cvref_t<C>>;
        template <class Q>
        using real_of = wsl::detail::numbers::dependent<Q, wsl::real>;

        template <class C>
        C evaluate(wsl::detail::numbers::elementary f, C const& x)
        {
            using F = typename C::value_type;
            using E = wsl::detail::numbers::certified_evaluator<wsl::detail::numbers::dependent<C, F>>;
            static_assert(requires { E::apply(f, F(), F()); },
                          "wsl::special_functions sur certified : inclure <wsl/numbers/real> (calcul par wsl::real)");
            auto const [lo, hi] = E::apply(f, x.lower(), x.upper());
            return C(wsl::detail::numbers::from_bounds, lo, hi);
        }
    }

#define WSL_SF_RIGOROUS(name)                                                                                          \
    template <detail::rigorous::real_number R>                                                                         \
    std::remove_cvref_t<R> name(R const& x)                                                                            \
    {                                                                                                                  \
        return std::remove_cvref_t<R>::apply(wsl::detail::numbers::elementary::name, x);                               \
    }                                                                                                                  \
    template <detail::rigorous::exact_number Q>                                                                        \
    detail::rigorous::real_of<Q> name(Q const& q)                                                                      \
    {                                                                                                                  \
        using R = detail::rigorous::real_of<Q>;                                                                        \
        return R::apply(wsl::detail::numbers::elementary::name, R(q));                                                 \
    }                                                                                                                  \
    template <detail::rigorous::certified_number C>                                                                    \
    std::remove_cvref_t<C> name(C const& x)                                                                            \
    {                                                                                                                  \
        return detail::rigorous::evaluate(wsl::detail::numbers::elementary::name, x);                                  \
    }
    WSL_SF_RIGOROUS(erf)
    WSL_SF_RIGOROUS(erfc)
    WSL_SF_RIGOROUS(erf_inv)
    WSL_SF_RIGOROUS(lgamma)
    WSL_SF_RIGOROUS(tgamma)
#undef WSL_SF_RIGOROUS
}
