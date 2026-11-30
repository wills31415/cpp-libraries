#pragma once

// Mesure image f#μ (μ ∘ f⁻¹) (design/interfaces.md, décisions 39 et 53) ; pour une loi de
// probabilité, la loi de f(X). Les capacités de l'image viennent de ce que l'application déclare.
//
//   meas::pushforward(N, meas::affine({.scale = 3, .shift = -1}))   // laws::normal : N(3μ − 1, 3σ)
//   meas::pushforward(T, meas::affine({.scale = -2, .shift = 5}))   // pushforward_measure<student_t<>, affine_map>
//   meas::pushforward(N, meas::increasing(exp, log, [](double y) { return 1 / y; }))   // la log-normale
//   meas::pushforward(N, [](double x) { return x * x; })            // tirage seul
//
// - Application quelconque : tirage f(x) seul ; la mesure image est sa propre référence.
// - Application affine x ↦ a x + b (meas::affine, a ≠ 0) d'une mesure réelle : une famille
//   fermée le déclare par affine_closure(X, a, b) -> L (normale, Cauchy, Laplace, logistique,
//   uniforme), fermée par changement d'échelle positif par scale_closure(X, c) ->
//   std::optional<L> (exponentielle, gamma, Weibull, Pareto, log-normale) : fonctions libres
//   trouvées par ADL (identités, que toute loi peut fournir). Avec affine_closure, a·X + b est
//   une loi de la famille, paramètres arrondis une fois ; avec scale_closure, aX garde ce type
//   mais toutes ses fonctions sont celles de la loi de la famille. Sinon, composition : densité
//   f(z)/|a|, z = (y − b)/a arrondi une fois ; répartition et survie échangées si a < 0 ;
//   quantile a·Q(p) + b (ou a·cQ(p) + b), un arrondi ; moments transformés. Une image affine se
//   compose : a'(aX + b) + b' = (a'a)X + (a'b + b'), coefficients arrondis une fois.
// - Bijection monotone déclarée (meas::increasing ou meas::decreasing : f, f⁻¹ et
//   facultativement (f⁻¹)') : répartition F(f⁻¹(y)) (survie si f décroît), quantiles f(Q(p)),
//   médiane, support f(support) ; densité f_X(f⁻¹(y)) |(f⁻¹)'(y)| si la dérivée est donnée. La
//   précision dépend de celle de f (special_functions la garantit, <cmath> non).
//
// Mesure de référence de l'image affine ou monotone : Lebesgue (ou le comptage) sur les
// nouveaux points si μ est à densité par rapport à Lebesgue (au comptage) ; la mesure image
// elle-même sinon. Tirage : f(x), x tiré selon μ ; approché (arrondi de f).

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
#include <random>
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

        // a x + b, arrondi une fois (x, a quelconques ; infinis et NaN propagés).
        constexpr double linear(double a, double x, double b) noexcept
        {
            if (b == 0)
                return rd::sd::unfused_mul(a, x);
            if (a == 0 || x == 0)
                return b;
            if (!rd::is_finite(a) || !rd::is_finite(x))
                return rd::sd::unfused_mul(a, x) + b;
            bool const negative = (a < 0) != (x < 0);
            return rd::affine_scaled(b, negative, rd::normalized(rd::magnitude(a), 0.0) * rd::normalized(rd::magnitude(x), 0.0));
        }

        // (y − b)/a, arrondi une fois.
        constexpr double unshift(double y, double b, double a) noexcept
        {
            if (!rd::is_finite(y))
                return y / a;
            auto const [d, e] = rd::sd::two_sum(y, -b);
            if (!rd::is_finite(d))                                          // y − b déborde
                return y / a - b / a;
            if (d == 0)
                return 0.0;
            bool const negative = (d < 0) != (a < 0);
            double const r = rd::rounded(rd::normalized(rd::magnitude(d), d < 0 ? -e : e) / rd::magnitude(a));
            return negative ? -r : r;
        }

        // Identités d'une famille, trouvées par ADL.
        template <class M>
        concept affine_closed = requires(M const& X) {
            { affine_closure(X, 1.0, 0.0) } -> std::same_as<M>;
        };
        template <class M>
        concept scale_closed = requires(M const& X) {
            { scale_closure(X, 1.0) } -> std::same_as<std::optional<M>>;
        };

        template <class R>
        inline constexpr bool is_lebesgue = false;
        template <class T>
        inline constexpr bool is_lebesgue<lebesgue_measure<T>> = true;
        template <class R>
        inline constexpr bool is_counting = false;
        template <class T>
        inline constexpr bool is_counting<counting_measure<T>> = true;

        // Référence d'une image affine ou monotone de μ, sur les points V : Lebesgue ou le
        // comptage si μ en a, l'image elle-même sinon.
        template <class V, class M, class Self>
        constexpr auto image_reference(M const& m, Self const& self)
        {
            using R = reference_measure_t<M>;
            (void)m;
            if constexpr (is_lebesgue<R>)
                return lebesgue_measure<V>{};
            else if constexpr (is_counting<R>)
                return counting_measure<V>{};
            else
                return self;
        }

        // Une image n'a qu'un tirage approché (arrondi de f).
        template <class M>
        struct approximate_sampling_base
        {
            friend constexpr bool operator==(approximate_sampling_base, approximate_sampling_base) noexcept = default;
        };
        template <class M>
            requires has_sampling<M>
        struct approximate_sampling_base<M>
        {
            static constexpr sampling_type<M> sampling = sampling_type<M>::approximate;
            friend constexpr bool operator==(approximate_sampling_base, approximate_sampling_base) noexcept = default;
        };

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
    // Application quelconque : tirage seul.
    // -----------------------------------------------------------------------
    template <measure M, class F>
    class pushforward_measure : public detail::approximate_sampling_base<M>, public detail::sampling_interface
    {
        static_assert(std::invocable<F const&, typename M::value_type>, "wsl::measure_theory::pushforward : f doit s'appliquer aux points de la mesure");

    public:
        using value_type = std::remove_cvref_t<std::invoke_result_t<F const&, typename M::value_type>>;

        constexpr pushforward_measure(M const& m, F f) : m_(m), f_(std::move(f)) {}

        constexpr M const& base() const noexcept { return m_; }
        constexpr F const& map() const noexcept { return f_; }
        constexpr pushforward_measure reference_measure() const { return *this; }

        // Tout le type (valeurs arithmétiques, μ munie d'un support).
        constexpr auto support() const noexcept
            requires std::is_arithmetic_v<value_type> && requires(M const& m) { m.support().lower; }
        {
            auto const [lo, up] = detail::whole_type<value_type>();
            return detail::rebind_interval_t<std::remove_cvref_t<decltype(m_.support())>, value_type>{lo, up};
        }

        template <std::uniform_random_bit_generator G>
            requires detail::samplable<M, G>
        constexpr value_type sample(G& g) const
        {
            return std::invoke(f_, m_.sample(g));
        }
        template <std::uniform_random_bit_generator G>
            requires detail::samplable<M, G>
        constexpr value_type sample(G& g, approximate_t) const
        {
            return std::invoke(f_, detail::approximate_sample(m_, g));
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
    class pushforward_measure<M, affine_map> : public detail::approximate_sampling_base<M>, public detail::sampling_interface
    {
    public:
        using value_type = typename M::value_type;
        using affine_base = M;

        constexpr pushforward_measure(M const& m, affine_map f) : m_(m), a_(f.scale), b_(f.shift)
        {
            if (!(a_ != 0) || !detail::rd::is_finite(a_) || !detail::rd::is_finite(b_))
                throw std::domain_error("wsl::measure_theory::pushforward : il faut scale non nul et shift fini");
            if constexpr (detail::scale_closed<M>)
                if (b_ == 0 && a_ > 0)
                    family_ = scale_closure(m_, a_);
        }

        constexpr M const& base() const noexcept { return m_; }
        constexpr affine_map map() const noexcept { return {a_, b_}; }
        constexpr double scale() const noexcept { return a_; }
        constexpr double shift() const noexcept { return b_; }

        constexpr auto reference_measure() const { return detail::image_reference<value_type>(m_, *this); }

        constexpr auto support() const noexcept requires requires(M const& m) { m.support().lower; m.support().upper; }
        {
            auto const s = m_.support();
            auto const u = image(s.lower), v = image(s.upper);
            using I = std::remove_cvref_t<decltype(s)>;
            return a_ > 0 ? I{u, v} : I{v, u};
        }

        constexpr value_type mean() const noexcept requires requires(M const& m) { m.mean(); }
        {
            if constexpr (detail::scale_closed<M>)
                if (family_)
                    return family_->mean();
            return image(m_.mean());
        }
        constexpr value_type median() const noexcept requires requires(M const& m) { m.median(); }
        {
            if constexpr (detail::scale_closed<M>)
                if (family_)
                    return family_->median();
            return image(m_.median());
        }
        constexpr value_type mode() const noexcept requires requires(M const& m) { m.mode(); }
        {
            if constexpr (detail::scale_closed<M>)
                if (family_)
                    return family_->mode();
            return image(m_.mode());
        }
        // a² v, arrondi une fois.
        constexpr value_type variance() const noexcept requires requires(M const& m) { m.variance(); }
        {
            if constexpr (detail::scale_closed<M>)
                if (family_)
                    return family_->variance();
            double const v = m_.variance();
            if (!(v > 0) || !detail::rd::is_finite(v))
                return static_cast<value_type>(v);
            detail::rd::scaled const s = detail::rd::normalized(detail::rd::magnitude(a_), 0.0);
            return static_cast<value_type>(detail::rd::rounded(s * s * detail::rd::normalized(v, 0.0)));
        }
        constexpr value_type skewness() const noexcept requires requires(M const& m) { m.skewness(); }
        {
            auto const s = m_.skewness();
            return a_ > 0 || s == 0 ? s : -s;
        }
        constexpr value_type excess_kurtosis() const noexcept requires requires(M const& m) { m.excess_kurtosis(); } { return m_.excess_kurtosis(); }
        // H + log|a|.
        constexpr value_type entropy() const noexcept requires requires(M const& m) { m.entropy(); }
        {
            if constexpr (detail::scale_closed<M>)
                if (family_)
                    return family_->entropy();
            auto const h = detail::rd::sum({double(m_.entropy()), 0.0}, detail::rd::log_precise(detail::rd::magnitude(a_)));
            return static_cast<value_type>(h.hi + h.lo);
        }

        constexpr value_type pdf(value_type y) const noexcept requires requires(M const& m, value_type x) { m.pdf(x); }
        {
            if constexpr (detail::scale_closed<M>)
                if (family_)
                    return family_->pdf(y);
            double const f = m_.pdf(preimage(y));
            return static_cast<value_type>(f / detail::rd::magnitude(a_));
        }
        constexpr value_type log_pdf(value_type y) const noexcept requires requires(M const& m, value_type x) { m.log_pdf(x); }
        {
            if constexpr (detail::scale_closed<M>)
                if (family_)
                    return family_->log_pdf(y);
            auto const la = detail::rd::log_precise(detail::rd::magnitude(a_));
            auto const l = detail::rd::sum({double(m_.log_pdf(preimage(y))), 0.0}, {-la.hi, -la.lo});
            return static_cast<value_type>(l.hi + l.lo);
        }
        constexpr value_type density(value_type y) const noexcept requires requires(M const& m, value_type x) { m.pdf(x); } { return pdf(y); }
        constexpr value_type log_density(value_type y) const noexcept requires requires(M const& m, value_type x) { m.log_pdf(x); } { return log_pdf(y); }

        // P(aX + b <= y) = P(X <= z) si a > 0, P(X >= z) sinon (loi continue).
        constexpr value_type cdf(value_type y) const noexcept requires requires(M const& m, value_type x) { m.cdf(x); m.ccdf(x); }
        {
            if constexpr (detail::scale_closed<M>)
                if (family_)
                    return family_->cdf(y);
            auto const z = preimage(y);
            return a_ > 0 ? m_.cdf(z) : m_.ccdf(z);
        }
        constexpr value_type ccdf(value_type y) const noexcept requires requires(M const& m, value_type x) { m.cdf(x); m.ccdf(x); }
        {
            if constexpr (detail::scale_closed<M>)
                if (family_)
                    return family_->ccdf(y);
            auto const z = preimage(y);
            return a_ > 0 ? m_.ccdf(z) : m_.cdf(z);
        }

        constexpr value_type quantile(double p) const requires requires(M const& m) { m.quantile(p); m.cquantile(p); }
        {
            if constexpr (detail::scale_closed<M>)
                if (family_)
                    return family_->quantile(p);
            return image(a_ > 0 ? m_.quantile(p) : m_.cquantile(p));
        }
        constexpr value_type cquantile(double q) const requires requires(M const& m) { m.quantile(q); m.cquantile(q); }
        {
            if constexpr (detail::scale_closed<M>)
                if (family_)
                    return family_->cquantile(q);
            return image(a_ > 0 ? m_.cquantile(q) : m_.quantile(q));
        }

        template <std::uniform_random_bit_generator G>
            requires detail::samplable<M, G>
        constexpr value_type sample(G& g) const
        {
            return image(m_.sample(g));
        }
        template <std::uniform_random_bit_generator G>
            requires detail::samplable<M, G>
        constexpr value_type sample(G& g, approximate_t) const
        {
            return image(detail::approximate_sample(m_, g));
        }

        friend constexpr bool operator==(pushforward_measure const& p, pushforward_measure const& q) noexcept
        {
            return p.m_ == q.m_ && p.a_ == q.a_ && p.b_ == q.b_;
        }

    private:
        constexpr value_type image(value_type x) const noexcept { return static_cast<value_type>(detail::linear(a_, double(x), b_)); }
        constexpr value_type preimage(value_type y) const noexcept { return static_cast<value_type>(detail::unshift(double(y), b_, a_)); }

        M m_;
        double a_, b_;
        std::optional<M> family_;                                           // aX dans la famille (scale_closure)
    };

    // -----------------------------------------------------------------------
    // Bijection monotone déclarée d'une mesure réelle.
    // -----------------------------------------------------------------------
    template <measure M, bool Increasing, class F, class G, class D>
        requires std::floating_point<typename M::value_type>
    class pushforward_measure<M, monotone_map<Increasing, F, G, D>> : public detail::approximate_sampling_base<M>, public detail::sampling_interface
    {
        using T = typename M::value_type;
        using Map = monotone_map<Increasing, F, G, D>;

    public:
        using value_type = std::invoke_result_t<F const&, T>;
        static_assert(std::is_floating_point_v<value_type>, "wsl::measure_theory::pushforward : f doit être à valeurs réelles");

        constexpr pushforward_measure(M const& m, Map f) : m_(m), f_(std::move(f)) {}

        constexpr M const& base() const noexcept { return m_; }
        constexpr Map const& map() const noexcept { return f_; }

        constexpr auto reference_measure() const { return detail::image_reference<value_type>(m_, *this); }

        constexpr auto support() const noexcept requires requires(M const& m) { m.support().lower; m.support().upper; }
        {
            auto const s = m_.support();
            value_type const a = forward(s.lower), b = forward(s.upper);
            using I = detail::rebind_interval_t<std::remove_cvref_t<decltype(s)>, value_type>;
            return Increasing ? I{a, b} : I{b, a};
        }
        constexpr value_type median() const requires requires(M const& m) { m.median(); } { return forward(m_.median()); }

        constexpr value_type cdf(value_type y) const requires requires(M const& m, T x) { m.cdf(x); m.ccdf(x); }
        {
            T const x = inverse(y);
            return static_cast<value_type>(Increasing ? m_.cdf(x) : m_.ccdf(x));
        }
        constexpr value_type ccdf(value_type y) const requires requires(M const& m, T x) { m.cdf(x); m.ccdf(x); }
        {
            T const x = inverse(y);
            return static_cast<value_type>(Increasing ? m_.ccdf(x) : m_.cdf(x));
        }
        constexpr value_type quantile(double p) const requires requires(M const& m) { m.quantile(p); m.cquantile(p); }
        {
            return forward(Increasing ? m_.quantile(p) : m_.cquantile(p));
        }
        constexpr value_type cquantile(double q) const requires requires(M const& m) { m.quantile(q); m.cquantile(q); }
        {
            return forward(Increasing ? m_.cquantile(q) : m_.quantile(q));
        }
        // f_X(f⁻¹(y)) |(f⁻¹)'(y)|, 0 hors de l'image du support.
        constexpr value_type pdf(value_type y) const requires Map::has_derivative && requires(M const& m, T x) { m.pdf(x); m.support(); }
        {
            auto const s = support();
            if (!(y >= s.lower && y <= s.upper))
                return y == y ? value_type(0) : y;
            double const d = std::invoke(f_.inverse_derivative, y);
            return static_cast<value_type>(detail::rd::sd::unfused_mul(double(m_.pdf(inverse(y))), d < 0 ? -d : d));
        }
        constexpr value_type log_pdf(value_type y) const requires Map::has_derivative && requires(M const& m, T x) { m.log_pdf(x); m.support(); }
        {
            auto const s = support();
            if (!(y >= s.lower && y <= s.upper))
                return y == y ? -std::numeric_limits<value_type>::infinity() : y;
            double const d = std::invoke(f_.inverse_derivative, y);
            return static_cast<value_type>(double(m_.log_pdf(inverse(y))) + detail::rd::pm::log(d < 0 ? -d : d));
        }
        constexpr value_type density(value_type y) const requires requires(pushforward_measure const& p) { p.pdf(y); } { return pdf(y); }
        constexpr value_type log_density(value_type y) const requires requires(pushforward_measure const& p) { p.log_pdf(y); } { return log_pdf(y); }

        template <std::uniform_random_bit_generator Gen>
            requires detail::samplable<M, Gen>
        constexpr value_type sample(Gen& g) const
        {
            return forward(m_.sample(g));
        }
        template <std::uniform_random_bit_generator Gen>
            requires detail::samplable<M, Gen>
        constexpr value_type sample(Gen& g, approximate_t) const
        {
            return forward(detail::approximate_sample(m_, g));
        }

    private:
        constexpr value_type forward(T x) const { return static_cast<value_type>(std::invoke(f_.forward, x)); }
        constexpr T inverse(value_type y) const { return static_cast<T>(std::invoke(f_.inverse, y)); }

        M m_;
        Map f_;
    };

    namespace detail::cpo
    {
        struct pushforward_fn
        {
            // f#μ ; affine : la loi de la famille si elle est fermée, une image affine composée
            // si μ en est déjà une.
            template <measure M, class F>
            constexpr auto operator()(M const& m, F f) const
            {
                if constexpr (std::same_as<F, affine_map> && std::floating_point<typename M::value_type>)
                {
                    if (!(f.scale != 0) || !rd::is_finite(f.scale) || !rd::is_finite(f.shift))
                        throw std::domain_error("wsl::measure_theory::pushforward : il faut scale non nul et shift fini");
                    if constexpr (affine_closed<M>)
                        return affine_closure(m, f.scale, f.shift);
                    else if constexpr (requires { typename M::affine_base; })
                        return pushforward_measure<typename M::affine_base, affine_map>(
                            m.base(), {.scale = rd::sd::unfused_mul(f.scale, m.scale()), .shift = linear(f.scale, m.shift(), f.shift)});
                    else
                        return pushforward_measure<M, affine_map>(m, f);
                }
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
