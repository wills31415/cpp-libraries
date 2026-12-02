#pragma once

// Les fonctions élémentaires sur les réels calculables (wsl::real ; décisions 61, 65 et 74 ;
// #108) : ef::exp(x) est le réel exp(x), calculé en précision arbitraire à la lecture. Sa lecture
// en double est l'arrondi correct de l'expression entière, et coïncide avec ef::exp(d, wsl::exact)
// quand x est le double d. Un argument hors du domaine (log d'un réel ≤ 0) : std::domain_error à
// la lecture.
//
//   wsl::real x = 2;
//   ef::exp(ef::log(x) / 3);        // ∛2, un seul arrondi à la lecture
//
// Sur un nombre exact (wsl::integer, wsl::rational), le résultat est aussi un wsl::real : ℚ n'est
// pas clos par exp, log, √… (décision 59) : ef::exp(wsl::rational(1, 2)), ef::sqrt(wsl::rational(4))
// (le réel 2). Il faut alors inclure <wsl/numbers/real>.
//
// Écrites contre l'interface de wsl::real sans l'inclure (décision 74).

#include <wsl/number.hpp>

#include <concepts>
#include <type_traits>

namespace wsl::elementary_functions
{
    namespace detail::reals
    {
        template <class R>
        concept real_number = wsl::detail::numbers::is_real<R>;
        // integer et rational : leur image par une fonction élémentaire est un réel.
        template <class Q>
        concept exact_number = std::same_as<std::remove_cvref_t<Q>, wsl::integer> || std::same_as<std::remove_cvref_t<Q>, wsl::rational>;
        template <class Q>
        using real_of = wsl::detail::numbers::dependent<Q, wsl::real>;
    }

#define WSL_EF_REAL(name)                                                                                              \
    template <detail::reals::real_number R>                                                                            \
    std::remove_cvref_t<R> name(R const& x)                                                                            \
    {                                                                                                                  \
        return std::remove_cvref_t<R>::apply(wsl::detail::numbers::elementary::name, x);                               \
    }                                                                                                                  \
    template <detail::reals::exact_number Q>                                                                           \
    detail::reals::real_of<Q> name(Q const& q)                                                                         \
    {                                                                                                                  \
        using R = detail::reals::real_of<Q>;                                                                           \
        return R::apply(wsl::detail::numbers::elementary::name, R(q));                                                 \
    }
    WSL_EF_REAL(exp)
    WSL_EF_REAL(exp2)
    WSL_EF_REAL(expm1)
    WSL_EF_REAL(log)
    WSL_EF_REAL(log2)
    WSL_EF_REAL(log10)
    WSL_EF_REAL(log1p)
    WSL_EF_REAL(sin)
    WSL_EF_REAL(cos)
    WSL_EF_REAL(tan)
    WSL_EF_REAL(atan)
    WSL_EF_REAL(cbrt)
    WSL_EF_REAL(sqrt)
#undef WSL_EF_REAL

    template <detail::reals::real_number R>
    std::remove_cvref_t<R> pow(R const& x, R const& y)
    {
        return std::remove_cvref_t<R>::apply_pow(x, y);
    }
    template <detail::reals::real_number R>
    std::remove_cvref_t<R> hypot(R const& x, R const& y)
    {
        return std::remove_cvref_t<R>::apply_hypot(x, y);
    }
    // atan2(y, x) : l'angle de (x, y) dans ]−π, π] (#125).
    template <detail::reals::real_number R>
    std::remove_cvref_t<R> atan2(R const& y, R const& x)
    {
        return std::remove_cvref_t<R>::apply_atan2(y, x);
    }
    template <detail::reals::exact_number Q>
    detail::reals::real_of<Q> atan2(Q const& y, Q const& x)
    {
        using R = detail::reals::real_of<Q>;
        return R::apply_atan2(R(y), R(x));
    }
    template <detail::reals::exact_number Q>
    detail::reals::real_of<Q> pow(Q const& x, Q const& y)
    {
        using R = detail::reals::real_of<Q>;
        return R::apply_pow(R(x), R(y));
    }
}
