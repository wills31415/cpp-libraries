#pragma once

// Mesure image f#μ (μ ∘ f⁻¹) (design/interfaces.md, décisions 39 et 53) ; pour une loi de
// probabilité, la loi de f(X). Les capacités de l'image viennent de ce que l'application déclare.
//
//   meas::pushforward(N, meas::affine({.scale = 3, .shift = -1}))   // laws::normal : N(3μ − 1, 3σ)
//   meas::pushforward(T, meas::affine({.scale = -2, .shift = 5}))   // pushforward_measure<student_t<>, affine_map>
//   meas::pushforward(N, meas::increasing(exp, log, [](double y) { return 1 / y; }))   // la log-normale
//   meas::pushforward(N, [](double x) { return x * x; })            // tirage seul
//
// - Application quelconque : référence f#ν, sans densité.
// - Identités (décision 56) : une famille fermée le déclare par le membre μ.pushforward(f), qui
//   rend une mesure (toujours vraie : a·N + b est une normale, paramètres arrondis une fois ;
//   Cauchy, Laplace, logistique, uniforme) ou std::optional<M> (vraie sous condition : c X, c > 0,
//   pour l'exponentielle, la gamma, Weibull, Pareto, la log-normale ; l'image garde alors son
//   type, mais toutes ses fonctions sont celles de la loi de la famille).
// - Application affine x ↦ a x + b (meas::affine, a ≠ 0) d'une mesure réelle, sans identité
//   toujours vraie : composition : densité
//   f(z)/|a|, z = (y − b)/a arrondi une fois ; répartition et survie échangées si a < 0 ;
//   quantile a·Q(p) + b (ou a·cQ(p) + b), un arrondi ; moments transformés. Une image affine se
//   compose : a'(aX + b) + b' = (a'a)X + (a'b + b'), coefficients arrondis une fois.
// - Bijection monotone déclarée (meas::increasing ou meas::decreasing : f, f⁻¹ et
//   facultativement (f⁻¹)') : répartition F(f⁻¹(y)) (survie si f décroît), quantiles f(Q(p)),
//   médiane, support f(support) ; densité f_X(f⁻¹(y)) |(f⁻¹)'(y)| si la dérivée est donnée. La
//   précision dépend de celle de f (special_functions la garantit, <cmath> non).
//
// Mesure de référence (décision 56) : l'image de la référence de μ, f#ν (μ ≪ ν ⇒ f#μ ≪ f#ν) ;
// Lebesgue (ou le comptage) sur les nouveaux points si ν en est un, pour une image affine ou
// monotone. Théorie de la mesure seulement (décision 56) : référence, densité, support ; pour une
// loi, répartition, quantiles, moments et tirage (f(x), approché) viennent de wsl::probability.

#include <wsl/measure_theory/detail/construction.hpp>
#include <wsl/measure_theory/measure.hpp>
#include <wsl/measure_theory/reference_measures.hpp>
#include <wsl/modes.hpp>
#include <wsl/random/detail/arithmetic.hpp>
#include <wsl/random/detail/float_math.hpp>

#include <concepts>
#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace wsl::inline WSL_DEFAULTS::measure_theory
{
    // Application affine x ↦ scale·x + shift.
    struct affine_map
    {
        double scale = 1;
        double shift = 0;
        friend constexpr bool operator==(affine_map, affine_map) noexcept = default;
    };
    constexpr affine_map affine(affine_map m) noexcept { return m; }

    // Bijection monotone : f, sa réciproque et, facultativement, la dérivée de la réciproque.
    struct no_derivative
    {
    };
    template <bool Increasing, class F, class G, class D = no_derivative>
    struct monotone_map
    {
        static constexpr bool is_increasing = Increasing;
        static constexpr bool has_derivative = !std::is_same_v<D, no_derivative>;
        F forward;
        G inverse;
        D inverse_derivative;
    };

    template <class F, class G>
    constexpr monotone_map<true, F, G> increasing(F f, G inverse) { return {f, inverse, {}}; }
    template <class F, class G, class D>
    constexpr monotone_map<true, F, G, D> increasing(F f, G inverse, D inverse_derivative) { return {f, inverse, inverse_derivative}; }
    template <class F, class G>
    constexpr monotone_map<false, F, G> decreasing(F f, G inverse) { return {f, inverse, {}}; }
    template <class F, class G, class D>
    constexpr monotone_map<false, F, G, D> decreasing(F f, G inverse, D inverse_derivative) { return {f, inverse, inverse_derivative}; }

    namespace detail
    {
        template <class T>
        struct is_monotone_map : std::false_type
        {
        };
        template <bool I, class F, class G, class D>
        struct is_monotone_map<monotone_map<I, F, G, D>> : std::true_type
        {
        };


        // Identités d'une famille (décision 56) : le membre μ.pushforward(f), qui rend une mesure
        // (identité toujours vraie) ou std::optional<M> (vraie sous condition).
        template <class M, class F>
        concept pushforward_closed = requires(M const& m, F const& f) {
            { m.pushforward(f) } -> measure;
        };
        template <class M, class F>
        concept conditionally_pushforward_closed = requires(M const& m, F const& f) {
            { m.pushforward(f) } -> std::same_as<std::optional<M>>;
        };
        template <class R>
        inline constexpr bool is_lebesgue = false;
        template <class T>
        inline constexpr bool is_lebesgue<lebesgue_measure<T>> = true;
        template <class R>
        inline constexpr bool is_counting = false;
        template <class T>
        inline constexpr bool is_counting<counting_measure<T>> = true;

        // Référence d'une image affine ou monotone de μ, sur les points V (décision 56) : l'image
        // de la référence ν de μ (μ ≪ ν ⇒ f#μ ≪ f#ν), simplifiée en Lebesgue ou en comptage quand ν
        // en est un (images invariantes à un facteur près).
        template <class V, class M, class F>
        constexpr auto image_reference(M const& m, F const& f);

        template <class T>
        constexpr std::pair<T, T> whole_type() noexcept
        {
            if constexpr (std::is_floating_point_v<T>)
                return {-std::numeric_limits<T>::infinity(), std::numeric_limits<T>::infinity()};
            else
                return {std::numeric_limits<T>::lowest(), std::numeric_limits<T>::max()};
        }
    }

    // -----------------------------------------------------------------------
    // Application quelconque.
    // -----------------------------------------------------------------------
    template <measure M, class F>
    class pushforward_measure : public detail::domain_extension<pushforward_measure<M, F>, M>
    {
        static_assert(std::invocable<F const&, typename M::value_type>, "wsl::measure_theory::pushforward : f doit s'appliquer aux points de la mesure");

    public:
        using value_type = std::remove_cvref_t<std::invoke_result_t<F const&, typename M::value_type>>;

        constexpr pushforward_measure(M const& m, F f) : m_(m), f_(std::move(f)) {}

        constexpr M const& base() const noexcept { return m_; }
        constexpr F const& map() const noexcept { return f_; }
        // f(x)
        constexpr value_type image(typename M::value_type const& x) const { return std::invoke(f_, x); }
        // f#ν, ν la référence de μ (décision 56).
        constexpr auto reference_measure() const { return pushforward_measure<reference_measure_t<M>, F>(measure_theory::reference_measure(m_), f_); }

        // Tout le type (valeurs arithmétiques, μ munie d'un support).
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr auto support(Mode...) const noexcept
            requires std::is_arithmetic_v<value_type> && requires(M const& m) { m.support().lower; }
        {
            auto const [lo, up] = detail::whole_type<value_type>();
            return detail::rebind_interval_t<std::remove_cvref_t<decltype(m_.support())>, value_type>{lo, up};
        }

    private:
        M m_;
        F f_;
    };

    // -----------------------------------------------------------------------
    // Application affine d'une mesure réelle.
    // -----------------------------------------------------------------------
    template <measure M>
        requires std::floating_point<typename M::value_type>
    class pushforward_measure<M, affine_map> : public detail::domain_extension<pushforward_measure<M, affine_map>, M>
    {
    public:
        using value_type = typename M::value_type;
        using affine_base = M;

        constexpr pushforward_measure(M const& m, affine_map f) : m_(m), a_(f.scale), b_(f.shift)
        {
            if (!(a_ != 0) || !detail::rd::is_finite(a_) || !detail::rd::is_finite(b_))
                throw std::domain_error("wsl::measure_theory::pushforward : il faut scale non nul et shift fini");
            if constexpr (detail::conditionally_pushforward_closed<M, affine_map>)
                family_ = m_.pushforward(affine_map{a_, b_});
        }

        constexpr M const& base() const noexcept { return m_; }
        constexpr affine_map map() const noexcept { return {a_, b_}; }
        constexpr double scale() const noexcept { return a_; }
        constexpr double shift() const noexcept { return b_; }
        // L'image dans la famille, quand l'identité sous condition tient.
        constexpr std::optional<M> const& family() const noexcept { return family_; }
        // a x + b et (y − b)/a, arrondis une fois.
        constexpr value_type image(value_type x) const noexcept { return static_cast<value_type>(detail::linear(a_, double(x), b_)); }
        constexpr value_type preimage(value_type y) const noexcept { return static_cast<value_type>(detail::unshift(double(y), b_, a_)); }

        constexpr auto reference_measure() const { return detail::image_reference<value_type>(m_, affine_map{a_, b_}); }

        template <class... Mode>

            requires mode_set<Mode...>

        constexpr auto support(Mode...) const noexcept requires requires(M const& m) { m.support().lower; m.support().upper; }
        {
            auto const s = m_.support();
            auto const u = image(s.lower), v = image(s.upper);
            using I = std::remove_cvref_t<decltype(s)>;
            return a_ > 0 ? I{u, v} : I{v, u};
        }

        // f(z)/|a|, z = (y − b)/a (la densité de la famille quand l'identité tient).
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr value_type density(value_type y, Mode...) const noexcept requires has_density<M>
        {
            if constexpr (detail::conditionally_pushforward_closed<M, affine_map>)
                if (family_)
                    return static_cast<value_type>(measure_theory::density(*family_, y, approximate));
            double const f = measure_theory::density(m_, preimage(y), approximate);
            return static_cast<value_type>(f / detail::rd::magnitude(a_));
        }
        // log f(z) − log|a|.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr value_type log_density(value_type y, Mode...) const noexcept requires has_log_density<M>
        {
            if constexpr (detail::conditionally_pushforward_closed<M, affine_map>)
                if (family_)
                    return static_cast<value_type>(measure_theory::log_density(*family_, y, approximate));
            auto const la = detail::rd::log_precise(detail::rd::magnitude(a_));
            auto const l = detail::rd::sum({double(measure_theory::log_density(m_, preimage(y), approximate)), 0.0}, {-la.hi, -la.lo});
            return static_cast<value_type>(l.hi + l.lo);
        }

        friend constexpr bool operator==(pushforward_measure const& p, pushforward_measure const& q) noexcept
        {
            return p.m_ == q.m_ && p.a_ == q.a_ && p.b_ == q.b_;
        }

    private:
        M m_;
        double a_, b_;
        std::optional<M> family_;                                           // l'image dans la famille, quand l'identité tient
    };

    // -----------------------------------------------------------------------
    // Bijection monotone déclarée d'une mesure réelle.
    // -----------------------------------------------------------------------
    template <measure M, bool Increasing, class F, class G, class D>
        requires std::floating_point<typename M::value_type>
    class pushforward_measure<M, monotone_map<Increasing, F, G, D>>
        : public detail::domain_extension<pushforward_measure<M, monotone_map<Increasing, F, G, D>>, M>
    {
        using T = typename M::value_type;
        using Map = monotone_map<Increasing, F, G, D>;

    public:
        using value_type = std::invoke_result_t<F const&, T>;
        static_assert(std::is_floating_point_v<value_type>, "wsl::measure_theory::pushforward : f doit être à valeurs réelles");

        constexpr pushforward_measure(M const& m, Map f) : m_(m), f_(std::move(f)) {}

        constexpr M const& base() const noexcept { return m_; }
        constexpr Map const& map() const noexcept { return f_; }
        // f(x) et f⁻¹(y).
        constexpr value_type image(T x) const { return static_cast<value_type>(std::invoke(f_.forward, x)); }
        constexpr T preimage(value_type y) const { return static_cast<T>(std::invoke(f_.inverse, y)); }

        constexpr auto reference_measure() const { return detail::image_reference<value_type>(m_, f_); }

        template <class... Mode>

            requires mode_set<Mode...>

        constexpr auto support(Mode...) const noexcept requires requires(M const& m) { m.support().lower; m.support().upper; }
        {
            auto const s = m_.support();
            value_type const a = image(s.lower), b = image(s.upper);
            using I = detail::rebind_interval_t<std::remove_cvref_t<decltype(s)>, value_type>;
            return Increasing ? I{a, b} : I{b, a};
        }
        // f_X(f⁻¹(y)) |(f⁻¹)'(y)|, 0 hors de l'image du support.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr value_type density(value_type y, Mode...) const requires Map::has_derivative && has_density<M> && requires(M const& m) { m.support(); }
        {
            auto const s = support();
            if (!(y >= s.lower && y <= s.upper))
                return y == y ? value_type(0) : y;
            double const d = std::invoke(f_.inverse_derivative, y);
            return static_cast<value_type>(detail::rd::sd::unfused_mul(double(measure_theory::density(m_, preimage(y), approximate)), d < 0 ? -d : d));
        }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr value_type log_density(value_type y, Mode...) const requires Map::has_derivative && has_log_density<M> && requires(M const& m) { m.support(); }
        {
            auto const s = support();
            if (!(y >= s.lower && y <= s.upper))
                return y == y ? -std::numeric_limits<value_type>::infinity() : y;
            double const d = std::invoke(f_.inverse_derivative, y);
            return static_cast<value_type>(double(measure_theory::log_density(m_, preimage(y), approximate)) + detail::rd::pm::log(d < 0 ? -d : d));
        }

    private:
        M m_;
        Map f_;
    };

    namespace detail
    {
        template <class V, class M, class F>
        constexpr auto image_reference(M const& m, F const& f)
        {
            using R = reference_measure_t<M>;
            if constexpr (is_lebesgue<R>)
                return lebesgue_measure<V>{};
            else if constexpr (is_counting<R>)
                return counting_measure<V>{};
            else
                return pushforward_measure<R, F>(measure_theory::reference_measure(m), f);
        }
    }

    namespace detail::cpo
    {
        struct pushforward_fn
        {
            // f#μ ; affine : la loi de la famille si elle est fermée, une image affine composée
            // si μ en est déjà une.
            template <measure M, class F>
            constexpr auto operator()(M const& m, F f) const
            {
                if constexpr (std::same_as<F, affine_map>)
                    if (!(f.scale != 0) || !rd::is_finite(f.scale) || !rd::is_finite(f.shift))
                        throw std::domain_error("wsl::measure_theory::pushforward : il faut scale non nul et shift fini");
                if constexpr (pushforward_closed<M, F>)
                    return m.pushforward(f);
                else if constexpr (std::same_as<F, affine_map> && std::floating_point<typename M::value_type> && requires { typename M::affine_base; })
                    return pushforward_measure<typename M::affine_base, affine_map>(
                        m.base(), {.scale = rd::sd::unfused_mul(f.scale, m.scale()), .shift = linear(f.scale, m.shift(), f.shift)});
                else
                    return pushforward_measure<M, F>(m, std::move(f));
            }
        };
    }
    inline namespace operations
    {
        inline constexpr detail::cpo::pushforward_fn pushforward{};
    }
}
