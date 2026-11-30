#pragma once

// Convolution μ ∗ ν (design/interfaces.md, décisions 39 et 53) : l'image de μ ⊗ ν par
// (x, y) ↦ x + y ; pour des lois, la loi de X + Y, X et Y indépendantes.
//
//   meas::convolution(laws::normal({.mean = 1, .stddev = 3}), laws::normal({.mean = 2, .stddev = 4}))   // normal : N(3, 5)
//   auto P = meas::convolution(laws::poisson({.mean = 2.0}), laws::binomial({.trials = 10, .p = 0.3}));  // convolution_measure
//   meas::density(P, 4); P.cdf(6); P.quantile(0.9); P.mean(); P(g);   // les quatre derniers : proba
//
// convolution(P, P) est la loi de la somme de deux copies indépendantes (celle de 2X
// seulement pour une loi stable). Différence : convolution(P, pushforward(Q, affine({.scale = -1}))).
//
// Identités (décision 56), par la fonction amie cachée convolution(X, Y) des mesures (pairs :
// règle des opérateurs de la bibliothèque standard), essayée dans les deux ordres :
//   - rendant une mesure : toujours vraie, la convolution est de ce type (normale + normale,
//     Cauchy + Cauchy, Poisson + Poisson, χ² + χ²), paramètres arrondis une fois ;
//   - rendant std::optional<R> : vraie sous condition (gamma + gamma de même intensité,
//     exponentielles, binomiales de même p) ; la convolution est convolution_measure, dont les
//     fonctions sont celles de R quand la condition tient.
// Sinon convolution_measure compose (théorie de la mesure, décision 56) : mesures discrètes :
// densité par convolution exacte (sommes finies de termes positifs, en double-double,
// O(longueur du support utile)). Une somme continue sans identité n'a pas de densité (pas de
// convolution numérique) : elle rend NaN quand la condition d'une identité échoue. Pour des lois,
// les moments (cumulants), la répartition, les quantiles et le tirage (x + y) viennent de
// wsl::probability. Mesure de référence : le comptage (deux mesures discrètes), Lebesgue (une composante
// à densité par rapport à Lebesgue), ν₁ ∗ ν₂ sinon (décision 56).


#include <wsl/measure_theory/detail/construction.hpp>
#include <wsl/measure_theory/detail/points.hpp>
#include <wsl/measure_theory/measure.hpp>
#include <wsl/measure_theory/reference_measures.hpp>
#include <wsl/modes.hpp>
#include <wsl/random/detail/arithmetic.hpp>
#include <wsl/random/detail/float_math.hpp>

#include <algorithm>
#include <concepts>
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace wsl::inline WSL_DEFAULTS::measure_theory
{
    namespace detail
    {
        template <class R>
        struct optional_value
        {
            using type = void;
        };
        template <class R>
        struct optional_value<std::optional<R>>
        {
            using type = R;
        };

        // Identités de la somme (décision 56) : la fonction amie cachée convolution(P, Q) des deux
        // mesures, trouvée par ADL, dans un ordre ou dans l'autre ; elle rend une mesure (identité
        // toujours vraie) ou un std::optional (vraie sous condition).
        namespace identities
        {
            void convolution() = delete;                                    // pilule empoisonnée : ADL seule

            template <class M1, class M2>
            concept direct = requires(M1 const& x, M2 const& y) { convolution(x, y); };
            template <class M1, class M2>
            concept reversed = !direct<M1, M2> && requires(M1 const& x, M2 const& y) { convolution(y, x); };

            template <class M1, class M2>
                requires direct<M1, M2> || reversed<M1, M2>
            constexpr auto of(M1 const& x, M2 const& y)
            {
                if constexpr (direct<M1, M2>)
                    return convolution(x, y);
                else
                    return convolution(y, x);
            }
        }
        template <class M1, class M2>
        concept has_convolution_identity = identities::direct<M1, M2> || identities::reversed<M1, M2>;
        template <class M1, class M2>
        using convolution_identity_t = decltype(identities::of(std::declval<M1 const&>(), std::declval<M2 const&>()));
        // Identité toujours vraie : la convolution est de ce type.
        template <class M1, class M2>
        concept convolution_closed = has_convolution_identity<M1, M2> && measure<convolution_identity_t<M1, M2>>;

        template <class A, class B>
        struct family_of
        {
            using type = void;
        };
        template <class A, class B>
            requires has_convolution_identity<A, B>
        struct family_of<A, B>
        {
            using type = typename optional_value<convolution_identity_t<A, B>>::type;
        };

    }

    template <measure M1, measure M2>
        requires std::same_as<typename M1::value_type, typename M2::value_type> && std::is_arithmetic_v<typename M1::value_type>
    class convolution_measure : public detail::domain_extension<convolution_measure<M1, M2>, M1, M2>
    {
    public:
        using value_type = typename M1::value_type;
        using family_type = typename detail::family_of<M1, M2>::type;      // void sans identité conditionnelle
        static constexpr bool continuous = std::is_floating_point_v<value_type>;
        static constexpr bool has_family = !std::is_void_v<family_type>;

    private:
        template <class M>
        static constexpr bool has_support = requires(M const& m) { m.support().lower; m.support().upper; };

    public:
        // Composantes discrètes, à densité et support : densité par convolution exacte.
        static constexpr bool convolvable = !continuous && has_density<M1> && has_density<M2> && has_support<M1> && has_support<M2>;

        constexpr convolution_measure(M1 const& x, M2 const& y) : x_(x), y_(y)
        {
            if constexpr (has_family)
                family_ = detail::identities::of(x_, y_);
        }

        constexpr M1 const& first() const noexcept { return x_; }
        constexpr M2 const& second() const noexcept { return y_; }
        // La mesure de la famille quand l'identité conditionnelle tient.
        constexpr auto const& family() const noexcept requires has_family { return family_; }

        constexpr auto reference_measure() const
        {
            using R1 = reference_measure_t<M1>;
            using R2 = reference_measure_t<M2>;
            if constexpr (!continuous && std::same_as<R1, counting_measure<value_type>> && std::same_as<R2, counting_measure<value_type>>)
                return counting_measure<value_type>{};
            else if constexpr (continuous && (std::same_as<R1, lebesgue_measure<value_type>> || std::same_as<R2, lebesgue_measure<value_type>>))
                return lebesgue_measure<value_type>{};
            else
                return convolution_measure<R1, R2>(measure_theory::reference_measure(x_), measure_theory::reference_measure(y_));   // ν₁ ∗ ν₂ (décision 56)
        }

        template <class... Mode>

            requires mode_set<Mode...>

        constexpr auto support(Mode...) const noexcept requires has_support<M1> && has_support<M2>
        {
            auto const a = x_.support(), b = y_.support();
            return std::remove_cvref_t<decltype(a)>{add(a.lower, b.lower), add(a.upper, b.upper)};
        }

        // Continue : seulement par une identité conditionnelle (NaN quand elle échoue).
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr value_type density(value_type x, Mode...) const noexcept requires continuous && has_family && has_density<family_type>
        {
            return family_ ? static_cast<value_type>(measure_theory::density(*family_, x, approximate)) : std::numeric_limits<value_type>::quiet_NaN();
        }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr value_type log_density(value_type x, Mode...) const noexcept requires continuous && has_family && has_log_density<family_type>
        {
            return family_ ? static_cast<value_type>(measure_theory::log_density(*family_, x, approximate)) : std::numeric_limits<value_type>::quiet_NaN();
        }
        // Discrète : Σⱼ μ({j}) ν({k − j}), en double-double (la densité de la famille si elle tient).
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double density(value_type k, Mode...) const noexcept requires convolvable
        {
            if constexpr (has_family)
                if (family_)
                    return double(measure_theory::density(*family_, k, approximate));
            auto const [lo, hi] = range(k);
            detail::rd::sd::double_double s{0.0, 0.0};
            for (value_type j = lo; j <= hi; ++j)
            {
                s = detail::rd::sum(s, detail::rd::product(double(measure_theory::density(x_, j, approximate)), double(measure_theory::density(y_, static_cast<value_type>(k - j), approximate))));
                if (j == hi)
                    break;
            }
            return s.hi + s.lo;
        }

        // x + y (saturée pour des entiers).
        static constexpr value_type add(value_type a, value_type b) noexcept
        {
            if constexpr (continuous)
                return a + b;
            else
                return detail::rd::saturated_sum(a, b);
        }
        // j tels que μ({j}) ν({k − j}) peut être non nul : [max(inf X, k − sup Y), min(sup X, k − inf Y)].
        constexpr std::pair<value_type, value_type> range(value_type k) const noexcept requires(!continuous) && has_support<M1> && has_support<M2>
        {
            auto const a = x_.support(), b = y_.support();
            value_type const lo = std::max(a.lower, detail::rd::saturated_difference(k, b.upper));
            value_type const hi = std::min(a.upper, detail::rd::saturated_difference(k, b.lower));
            return {lo, hi};
        }

        friend constexpr bool operator==(convolution_measure const& a, convolution_measure const& b) noexcept { return a.x_ == b.x_ && a.y_ == b.y_; }

    private:
        M1 x_;
        M2 y_;
        struct no_family
        {
            friend constexpr bool operator==(no_family, no_family) noexcept = default;
        };
        [[no_unique_address]] std::conditional_t<has_family, std::optional<std::conditional_t<has_family, family_type, int>>, no_family> family_{};
    };

    namespace detail::cpo
    {
        struct convolution_fn
        {
            // μ ∗ ν ; la mesure de la famille si l'identité est toujours vraie (normale ∗ normale…).
            template <measure M1, measure M2>
                requires std::same_as<typename M1::value_type, typename M2::value_type> && std::is_arithmetic_v<typename M1::value_type>
            constexpr auto operator()(M1 const& x, M2 const& y) const
            {
                if constexpr (convolution_closed<M1, M2>)
                    return identities::of(x, y);
                else
                    return convolution_measure<M1, M2>(x, y);
            }
        };
    }
    inline namespace operations
    {
        inline constexpr detail::cpo::convolution_fn convolution{};
    }
}
