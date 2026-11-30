#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>

// Identités de l'algèbre des lois (design/interfaces.md, décision 53) : familles fermées par
// image affine (affine_closure : normale, Cauchy, Laplace, logistique, uniforme) et par
// changement d'échelle positif (scale_closure : exponentielle, gamma, Weibull, Pareto,
// log-normale). Fonctions libres trouvées par ADL par meas::pushforward (<wsl/measure_theory>),
// que toute loi peut fournir ; paramètres arrondis une fois.
//
//   meas::pushforward(N, meas::affine({.scale = 3, .shift = -1}))   // laws::normal<>

#include <wsl/measure_theory/pushforward.hpp>
#include <wsl/probability/law.hpp>
#include <wsl/probability/laws/basic.hpp>
#include <wsl/probability/laws/cauchy.hpp>
#include <wsl/probability/laws/exponential.hpp>
#include <wsl/probability/laws/gamma.hpp>
#include <wsl/probability/laws/laplace.hpp>
#include <wsl/probability/laws/logistic.hpp>
#include <wsl/probability/laws/lognormal.hpp>
#include <wsl/probability/laws/normal.hpp>
#include <wsl/probability/laws/pareto.hpp>
#include <wsl/probability/laws/weibull.hpp>
#include <wsl/random/detail/arithmetic.hpp>

#include <concepts>
#include <optional>

namespace wsl::inline WSL_DEFAULTS::probability
{
    namespace detail
    {
        using measure_theory::detail::linear;
    }

    template <class L>
    concept affine_closed = real_law<L> && measure_theory::detail::affine_closed<L>;
    template <class L>
    concept scale_closed = real_law<L> && measure_theory::detail::scale_closed<L>;

    // -----------------------------------------------------------------------
    // Identités : familles fermées.
    // -----------------------------------------------------------------------
    template <laws::law_real T>
    constexpr laws::normal<T> affine_closure(laws::normal<T> const& X, double a, double b)
    {
        // variance a² v (double-double : un arrondi à 2^-106 au plus), moyenne a μ + b arrondie une fois
        detail::scaled const a2 = detail::normalized(detail::magnitude(a), 0.0) * detail::normalized(detail::magnitude(a), 0.0);
        return laws::normal<T>(static_cast<T>(detail::linear(a, double(X.mean()), b)), a2 * X.exact_variance());
    }
    template <laws::law_real T>
    constexpr laws::cauchy<T> affine_closure(laws::cauchy<T> const& X, double a, double b)
    {
        return laws::cauchy<T>({.location = static_cast<T>(detail::linear(a, double(X.location()), b)), .scale = static_cast<T>(detail::sd::unfused_mul(detail::magnitude(a), double(X.scale())))});
    }
    template <laws::law_real T>
    constexpr laws::laplace<T> affine_closure(laws::laplace<T> const& X, double a, double b)
    {
        return laws::laplace<T>({.location = static_cast<T>(detail::linear(a, double(X.location()), b)), .scale = static_cast<T>(detail::sd::unfused_mul(detail::magnitude(a), double(X.scale())))});
    }
    template <laws::law_real T>
    constexpr laws::logistic<T> affine_closure(laws::logistic<T> const& X, double a, double b)
    {
        return laws::logistic<T>({.location = static_cast<T>(detail::linear(a, double(X.location()), b)), .scale = static_cast<T>(detail::sd::unfused_mul(detail::magnitude(a), double(X.scale())))});
    }
    template <laws::law_real T>
    constexpr laws::uniform<T> affine_closure(laws::uniform<T> const& X, double a, double b)
    {
        auto const u = static_cast<T>(detail::linear(a, double(X.lower()), b)), v = static_cast<T>(detail::linear(a, double(X.upper()), b));
        return a > 0 ? laws::uniform<T>({.lower = u, .upper = v}) : laws::uniform<T>({.lower = v, .upper = u});
    }

    template <laws::law_real T>
    constexpr std::optional<laws::exponential<T>> scale_closure(laws::exponential<T> const& X, double c) noexcept
    {
        auto const l = X.exact_rate().divided(c);                           // λ/c exact
        if (!l)
            return std::nullopt;
        auto const [r, s] = detail::parameters_of(*l);
        return laws::exponential<T>({.rate = r, .scale = s});
    }
    template <laws::law_real T>
    constexpr std::optional<laws::weibull<T>> scale_closure(laws::weibull<T> const& X, double c) noexcept
    {
        auto const l = static_cast<T>(detail::sd::unfused_mul(double(X.scale()), c));
        if (!(l > 0) || !detail::is_finite(l))
            return std::nullopt;
        return laws::weibull<T>({.scale = l, .shape = X.shape()});
    }
    template <laws::law_real T>
    constexpr std::optional<laws::pareto<T>> scale_closure(laws::pareto<T> const& X, double c) noexcept
    {
        auto const x = static_cast<T>(detail::sd::unfused_mul(double(X.scale()), c));
        if (!(x > 0) || !detail::is_finite(x))
            return std::nullopt;
        return laws::pareto<T>({.scale = x, .shape = X.shape()});
    }
    // c e^Y = e^{Y + log c} : μ + log c, arrondi une fois.
    template <laws::law_real T>
    constexpr std::optional<laws::lognormal<T>> scale_closure(laws::lognormal<T> const& X, double c) noexcept
    {
        auto const m = detail::sum({double(X.log_mean()), 0.0}, detail::log_precise(c));
        auto const mu = static_cast<T>(m.hi + m.lo);
        if (!detail::is_finite(mu))
            return std::nullopt;
        return laws::lognormal<T>({.log_mean = mu, .log_stddev = X.log_stddev()});
    }
}
