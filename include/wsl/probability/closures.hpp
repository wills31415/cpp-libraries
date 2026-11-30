#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>

// Identités de l'algèbre des lois (design/interfaces.md, décision 53) : familles fermées par
// image affine (affine_closure : normale, Cauchy, Laplace, logistique, uniforme) et par
// changement d'échelle positif (scale_closure : exponentielle, gamma, Weibull, Pareto,
// log-normale), et par somme indépendante (sum_closure : normale, Cauchy, Poisson, χ² ; sous
// condition, rendant std::optional : gamma de même intensité, exponentielles, binomiales de même
// p). Fonctions libres trouvées par ADL par meas::pushforward et meas::convolution
// (<wsl/measure_theory>), que toute loi peut fournir ; paramètres arrondis une fois.
//
//   meas::pushforward(N, meas::affine({.scale = 3, .shift = -1}))   // laws::normal<>

#include <wsl/measure_theory/convolution.hpp>
#include <wsl/measure_theory/pushforward.hpp>
#include <wsl/probability/law.hpp>
#include <wsl/probability/laws/basic.hpp>
#include <wsl/probability/laws/binomial.hpp>
#include <wsl/probability/laws/cauchy.hpp>
#include <wsl/probability/laws/chi_squared.hpp>
#include <wsl/probability/laws/exponential.hpp>
#include <wsl/probability/laws/gamma.hpp>
#include <wsl/probability/laws/laplace.hpp>
#include <wsl/probability/laws/logistic.hpp>
#include <wsl/probability/laws/lognormal.hpp>
#include <wsl/probability/laws/normal.hpp>
#include <wsl/probability/laws/pareto.hpp>
#include <wsl/probability/laws/poisson.hpp>
#include <wsl/probability/laws/weibull.hpp>
#include <wsl/random/detail/arithmetic.hpp>

#include <concepts>
#include <limits>
#include <optional>
#include <utility>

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

    // -----------------------------------------------------------------------
    // Identités de la somme indépendante.
    // -----------------------------------------------------------------------
    template <laws::law_real T>
    constexpr laws::normal<T> sum_closure(laws::normal<T> const& X, laws::normal<T> const& Y)
    {
        // variances additionnées (double-double), moyennes additionnées et arrondies une fois
        return laws::normal<T>(static_cast<T>(double(X.mean()) + double(Y.mean())), detail::add_scaled(X.exact_variance(), Y.exact_variance()));
    }
    template <laws::law_real T>
    constexpr laws::cauchy<T> sum_closure(laws::cauchy<T> const& X, laws::cauchy<T> const& Y)
    {
        return laws::cauchy<T>({.location = static_cast<T>(double(X.location()) + double(Y.location())), .scale = static_cast<T>(double(X.scale()) + double(Y.scale()))});
    }
    template <laws::law_integer I>
    constexpr laws::poisson<I> sum_closure(laws::poisson<I> const& X, laws::poisson<I> const& Y)
    {
        return laws::poisson<I>({.mean = X.mean() + Y.mean()});
    }
    template <laws::law_real T>
    constexpr laws::chi_squared<T> sum_closure(laws::chi_squared<T> const& X, laws::chi_squared<T> const& Y)
    {
        return laws::chi_squared<T>({.degrees_of_freedom = static_cast<T>(double(X.degrees_of_freedom()) + double(Y.degrees_of_freedom()))});
    }
    // E(λ) = gamma(1, λ).
    template <laws::law_real T>
    constexpr std::optional<laws::gamma<T>> sum_closure(laws::exponential<T> const& X, laws::exponential<T> const& Y) noexcept
    {
        if (!(X.exact_rate() == Y.exact_rate()))
            return std::nullopt;
        auto const [r, s] = detail::parameters_of(X.exact_rate());
        return laws::gamma<T>({.rate = r, .scale = s, .shape = T(2)});
    }
    template <laws::law_real T>
    constexpr std::optional<laws::gamma<T>> sum_closure(laws::gamma<T> const& X, laws::exponential<T> const& Y) noexcept
    {
        auto const [r, s] = detail::parameters_of(Y.exact_rate());
        return sum_closure(X, laws::gamma<T>({.rate = r, .scale = s, .shape = T(1)}));
    }
    template <laws::law_real T>
    constexpr std::optional<laws::gamma<T>> sum_closure(laws::exponential<T> const& X, laws::gamma<T> const& Y) noexcept
    {
        auto const [r, s] = detail::parameters_of(X.exact_rate());
        return sum_closure(Y, laws::gamma<T>({.rate = r, .scale = s, .shape = T(1)}));
    }
    template <laws::law_integer I>
    constexpr std::optional<laws::binomial<I>> sum_closure(laws::binomial<I> const& X, laws::binomial<I> const& Y) noexcept
    {
        if (!(X.p() == Y.p()) || X.trials() > std::numeric_limits<I>::max() - Y.trials())
            return std::nullopt;
        return laws::binomial<I>({.trials = static_cast<I>(X.trials() + Y.trials()), .p = X.p()});
    }

    template <class L1, class L2>
    concept has_sum_closure = requires(L1 const& x, L2 const& y) { sum_closure(x, y); };

    template <class L1, class L2>
    using sum_closure_t = decltype(sum_closure(std::declval<L1 const&>(), std::declval<L2 const&>()));

    // Identité toujours vraie : la convolution est de ce type.
    template <class L1, class L2>
    concept sum_closed = has_sum_closure<L1, L2> && probability_law<sum_closure_t<L1, L2>>;

}
