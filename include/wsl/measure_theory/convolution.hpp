#pragma once

// Convolution μ ∗ ν (design/interfaces.md, décisions 39 et 53) : l'image de μ ⊗ ν par
// (x, y) ↦ x + y ; pour des lois, la loi de X + Y, X et Y indépendantes.
//
//   meas::convolution(laws::normal({.mean = 1, .stddev = 3}), laws::normal({.mean = 2, .stddev = 4}))   // normal : N(3, 5)
//   auto P = meas::convolution(laws::poisson({.mean = 2.0}), laws::binomial({.trials = 10, .p = 0.3}));  // convolution_measure
//   P.pmf(4); P.cdf(6); P.quantile(0.9); P.mean(); P(g);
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
// Sinon convolution_measure compose (capacités lues sur les membres des composantes,
// décision 54) : moments par les cumulants (κ₁, κ₂, κ₃, κ₄ s'ajoutent) ; mesures discrètes :
// masse, répartition et survie par convolution exacte (sommes finies de termes positifs, en
// double-double, O(longueur du support utile)), quantile exact de cette répartition. Une somme
// continue sans identité n'a ni densité ni répartition (pas de convolution numérique) : ses
// fonctions rendent NaN, et quantile lève std::domain_error, quand la condition d'une identité
// échoue. Mesure de référence : le comptage (deux mesures discrètes), Lebesgue (une composante
// à densité par rapport à Lebesgue), ν₁ ∗ ν₂ sinon (décision 56).
//
// Tirage : x + y, x et y tirés dans cet ordre (exact pour des lois discrètes exactes ;
// arrondi une fois pour des réels).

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
#include <random>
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

        // Exact pour deux mesures discrètes à tirage exact.
        template <class M1, class M2, bool Discrete>
        struct convolution_sampling_base
        {
            friend constexpr bool operator==(convolution_sampling_base, convolution_sampling_base) noexcept = default;
        };
        template <class M1, class M2, bool Discrete>
            requires has_sampling<M1> && has_sampling<M2> && std::same_as<sampling_type<M1>, sampling_type<M2>>
        struct convolution_sampling_base<M1, M2, Discrete>
        {
            static constexpr sampling_type<M1> sampling =
                Discrete && M1::sampling == sampling_type<M1>::exact && M2::sampling == sampling_type<M1>::exact ? sampling_type<M1>::exact
                                                                                                                 : sampling_type<M1>::approximate;
            friend constexpr bool operator==(convolution_sampling_base, convolution_sampling_base) noexcept = default;
        };
    }

    template <measure M1, measure M2>
        requires std::same_as<typename M1::value_type, typename M2::value_type> && std::is_arithmetic_v<typename M1::value_type>
    class convolution_measure
        : public detail::convolution_sampling_base<M1, M2, !std::is_floating_point_v<typename M1::value_type>>, public detail::sampling_interface
    {
    public:
        using value_type = typename M1::value_type;
        using family_type = typename detail::family_of<M1, M2>::type;      // void sans identité conditionnelle
        static constexpr bool continuous = std::is_floating_point_v<value_type>;
        static constexpr bool has_family = !std::is_void_v<family_type>;
        using moment_type = std::conditional_t<continuous, value_type, double>;

    private:
        template <class M>
        static constexpr bool has_mean = requires(M const& m) { m.mean(); };
        template <class M>
        static constexpr bool has_variance = requires(M const& m) { m.variance(); };
        template <class M>
        static constexpr bool has_skewness = requires(M const& m) { m.skewness(); };
        template <class M>
        static constexpr bool has_excess_kurtosis = requires(M const& m) { m.excess_kurtosis(); };
        template <class M>
        static constexpr bool has_support = requires(M const& m) { m.support().lower; m.support().upper; };
        template <class M>
        static constexpr bool point_functions = requires(M const& m, value_type x) { m.pmf(x); m.cdf(x); m.ccdf(x); };

    public:
        constexpr convolution_measure(M1 const& x, M2 const& y) : x_(x), y_(y)
        {
            if constexpr (has_family)
                family_ = detail::identities::of(x_, y_);
        }

        constexpr M1 const& first() const noexcept { return x_; }
        constexpr M2 const& second() const noexcept { return y_; }
        // La loi de la famille quand l'identité conditionnelle tient.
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

        constexpr auto support() const noexcept requires has_support<M1> && has_support<M2>
        {
            auto const a = x_.support(), b = y_.support();
            return std::remove_cvref_t<decltype(a)>{add(a.lower, b.lower), add(a.upper, b.upper)};
        }

        // Cumulants : κ₁ et κ₂ s'ajoutent…
        constexpr moment_type mean() const noexcept requires has_mean<M1> && has_mean<M2>
        {
            if constexpr (has_family && has_mean<family_type>)
                if (family_)
                    return static_cast<moment_type>(family_->mean());
            return static_cast<moment_type>(double(x_.mean()) + double(y_.mean()));
        }
        constexpr moment_type variance() const noexcept requires has_variance<M1> && has_variance<M2>
        {
            if constexpr (has_family && has_variance<family_type>)
                if (family_)
                    return static_cast<moment_type>(family_->variance());
            return static_cast<moment_type>(double(x_.variance()) + double(y_.variance()));
        }
        // … ainsi que κ₃ = γ₁ σ³ et κ₄ = γ₂ σ⁴.
        constexpr moment_type skewness() const noexcept requires has_variance<M1> && has_variance<M2> && has_skewness<M1> && has_skewness<M2>
        {
            namespace fp = detail::rd::sd;
            namespace pm = detail::rd::pm;
            if constexpr (has_family && has_skewness<family_type>)
                if (family_)
                    return static_cast<moment_type>(family_->skewness());
            double const v1 = x_.variance(), v2 = y_.variance(), v = v1 + v2;
            double const k3 = fp::unfused_mul(double(x_.skewness()), fp::unfused_mul(v1, pm::sqrt(v1))) + fp::unfused_mul(double(y_.skewness()), fp::unfused_mul(v2, pm::sqrt(v2)));
            return static_cast<moment_type>(k3 / (v * pm::sqrt(v)));
        }
        constexpr moment_type excess_kurtosis() const noexcept
            requires has_variance<M1> && has_variance<M2> && has_excess_kurtosis<M1> && has_excess_kurtosis<M2>
        {
            namespace fp = detail::rd::sd;
            if constexpr (has_family && has_excess_kurtosis<family_type>)
                if (family_)
                    return static_cast<moment_type>(family_->excess_kurtosis());
            double const v1 = x_.variance(), v2 = y_.variance(), v = v1 + v2;
            double const k4 = fp::unfused_mul(double(x_.excess_kurtosis()), fp::unfused_mul(v1, v1)) + fp::unfused_mul(double(y_.excess_kurtosis()), fp::unfused_mul(v2, v2));
            return static_cast<moment_type>(k4 / fp::unfused_mul(v, v));
        }

        // ---- Mesures continues : seulement par une identité conditionnelle ----
        constexpr value_type pdf(value_type x) const noexcept requires continuous && has_family && requires(family_type const& F, value_type v) { F.pdf(v); }
        {
            return family_ ? family_->pdf(x) : std::numeric_limits<value_type>::quiet_NaN();
        }
        constexpr value_type log_pdf(value_type x) const noexcept requires continuous && has_family && requires(family_type const& F, value_type v) { F.log_pdf(v); }
        {
            return family_ ? family_->log_pdf(x) : std::numeric_limits<value_type>::quiet_NaN();
        }
        constexpr value_type cdf(value_type x) const noexcept requires continuous && has_family && requires(family_type const& F, value_type v) { F.cdf(v); }
        {
            return family_ ? family_->cdf(x) : std::numeric_limits<value_type>::quiet_NaN();
        }
        constexpr value_type ccdf(value_type x) const noexcept requires continuous && has_family && requires(family_type const& F, value_type v) { F.ccdf(v); }
        {
            return family_ ? family_->ccdf(x) : std::numeric_limits<value_type>::quiet_NaN();
        }
        constexpr value_type quantile(double p) const requires continuous && has_family && requires(family_type const& F, double u) { F.quantile(u); }
        {
            if (!family_)
                throw std::domain_error("wsl::measure_theory::convolution : quantile d'une somme indépendante sans forme connue");
            return family_->quantile(p);
        }
        constexpr value_type cquantile(double q) const requires continuous && has_family && requires(family_type const& F, double u) { F.cquantile(u); }
        {
            if (!family_)
                throw std::domain_error("wsl::measure_theory::convolution : cquantile d'une somme indépendante sans forme connue");
            return family_->cquantile(q);
        }

        // ---- Mesures discrètes : convolution ----
        static constexpr bool convolvable = !continuous && point_functions<M1> && point_functions<M2> && has_support<M1> && has_support<M2>;

        // Σⱼ P(X = j) P(Y = k − j)
        constexpr double pmf(value_type k) const noexcept requires convolvable
        {
            if constexpr (has_family)
                if (family_)
                    return family_->pmf(k);
            auto const [lo, hi] = range(k);
            detail::rd::sd::double_double s{0.0, 0.0};
            for (value_type j = lo; j <= hi; ++j)
            {
                s = detail::rd::sum(s, detail::rd::product(double(x_.pmf(j)), double(y_.pmf(static_cast<value_type>(k - j)))));
                if (j == hi)
                    break;
            }
            return s.hi + s.lo;
        }
        // P(X <= k − sup Y − 1) + Σⱼ P(X = j) P(Y <= k − j)
        constexpr double cdf(value_type k) const noexcept requires convolvable
        {
            if constexpr (has_family)
                if (family_)
                    return family_->cdf(k);
            auto const s = cdf_dd(k);
            return clamp01(s.hi + s.lo);
        }
        // Σⱼ P(X = j) P(Y > k − j) + P(X > k − inf Y)
        constexpr double ccdf(value_type k) const noexcept requires convolvable
        {
            if constexpr (has_family)
                if (family_)
                    return family_->ccdf(k);
            auto const s = ccdf_dd(k);
            return clamp01(s.hi + s.lo);
        }
        // Plus petit k tel que P(X + Y <= k) >= p.
        constexpr value_type quantile(double p) const requires convolvable
        {
            if (!(p >= 0 && p <= 1))
                throw std::domain_error("wsl::measure_theory::convolution : quantile, p doit être dans [0, 1]");
            if constexpr (has_family && requires(family_type const& F) { F.quantile(p); })
                if (family_)
                    return family_->quantile(p);
            auto const [low, high] = support();
            if (p == 0)
                return low;
            if (p == 1)
                return high;
            value_type guess = low;
            if constexpr (requires { x_.quantile(p); y_.quantile(p); })
                guess = detail::rd::saturated_sum(x_.quantile(p), y_.quantile(p));
            double const q = 1.0 - p;                                       // utilisé pour p > ½ : exact
            auto const ge = [&](value_type k) { return p <= 0.5 ? detail::rd::at_least(cdf_dd(k), p) : detail::rd::at_most(ccdf_dd(k), q); };
            return detail::rd::smallest_true(guess, low, high, ge);
        }
        constexpr double density(value_type x) const noexcept
            requires requires(convolution_measure const& S, value_type v) { S.pmf(v); } || requires(convolution_measure const& S, value_type v) { S.pdf(v); }
        {
            if constexpr (continuous)
                return pdf(x);
            else
                return pmf(x);
        }

        template <std::uniform_random_bit_generator G>
            requires detail::samplable<M1, G> && detail::samplable<M2, G>
        constexpr value_type sample(G& g) const
        {
            value_type const a = x_.sample(g);
            value_type const b = y_.sample(g);
            return add(a, b);
        }
        template <std::uniform_random_bit_generator G>
            requires detail::samplable<M1, G> && detail::samplable<M2, G>
        constexpr value_type sample(G& g, approximate_t) const
        {
            value_type const a = detail::approximate_sample(x_, g);
            value_type const b = detail::approximate_sample(y_, g);
            return add(a, b);
        }

        friend constexpr bool operator==(convolution_measure const& a, convolution_measure const& b) noexcept { return a.x_ == b.x_ && a.y_ == b.y_; }

    private:
        static constexpr double clamp01(double v) noexcept { return v < 0 ? 0.0 : v > 1 ? 1.0 : v; }

        static constexpr value_type add(value_type a, value_type b) noexcept
        {
            if constexpr (continuous)
                return a + b;
            else
                return detail::rd::saturated_sum(a, b);
        }

        // j tels que P(X = j) P(Y = k − j) peut être non nul : [max(inf X, k − sup Y), min(sup X, k − inf Y)].
        constexpr std::pair<value_type, value_type> range(value_type k) const noexcept
        {
            auto const a = x_.support(), b = y_.support();
            value_type const lo = std::max(a.lower, detail::rd::saturated_difference(k, b.upper));
            value_type const hi = std::min(a.upper, detail::rd::saturated_difference(k, b.lower));
            return {lo, hi};
        }

        // Somme de termes positifs, en double-double.
        template <class F>
        constexpr detail::rd::sd::double_double convolve(value_type k, F f) const
        {
            auto const [lo, hi] = range(k);
            detail::rd::sd::double_double s{0.0, 0.0};
            for (value_type j = lo; j <= hi; ++j)
            {
                s = detail::rd::sum(s, detail::rd::product(double(x_.pmf(j)), f(static_cast<value_type>(k - j))));
                if (j == hi)
                    break;
            }
            return s;
        }
        constexpr detail::rd::sd::double_double cdf_dd(value_type k) const
        {
            auto s = convolve(k, [&](value_type m) { return double(y_.cdf(m)); });
            auto const b = y_.support().upper;
            if (b < std::numeric_limits<value_type>::max())                // j < k − sup Y : P(Y <= k − j) = 1
            {
                value_type const edge = detail::rd::saturated_difference(detail::rd::saturated_difference(k, b), value_type(1));
                if (edge >= x_.support().lower)
                    s = detail::rd::sum(s, {double(x_.cdf(edge)), 0.0});
            }
            return s;
        }
        constexpr detail::rd::sd::double_double ccdf_dd(value_type k) const
        {
            auto s = convolve(k, [&](value_type m) { return double(y_.ccdf(m)); });
            value_type const edge = detail::rd::saturated_difference(k, y_.support().lower);   // j > k − inf Y : P(Y > k − j) = 1
            if (edge < x_.support().upper)
                s = detail::rd::sum(s, {double(x_.ccdf(edge)), 0.0});
            return s;
        }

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
