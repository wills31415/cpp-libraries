#pragma once

// Somme pondérée w₁μ₁ + … + wₙμₙ (design/interfaces.md, décision 53) : une mesure, de masse
// Σ wᵢ μᵢ(E) ; normalisée, c'est un mélange (proba::mixture = proba::normalize ∘
// meas::weighted_sum).
//
//   auto S = meas::weighted_sum(meas::weighted(2.0, N), meas::weighted(3.0, G));
//   meas::density(S, 0.5);   // 2 f_N(0,5) + 3 f_G(0,5)
//   meas::total_mass(S);     // 5
//
// Composantes de même type de points, poids finis >= 0. Mesure de référence : celle des
// composantes quand elles ont toutes la même (même type, sans état) ; sinon Σ νᵢ, sans densité
// (somme de références différentes, décisions 53, point 6, et 56). Densité
// Σ wᵢ fᵢ (pdf, pmf de même), répartition et survie Σ wᵢ Fᵢ (masses de ]−∞, x] et ]x, +∞[) :
// produits sans erreur, somme en double-double, un arrondi final. Pas de tirage : une somme
// pondérée n'est pas une loi ; proba::normalize en fait une.

#include <wsl/measure_theory/detail/construction.hpp>
#include <wsl/measure_theory/measure.hpp>
#include <wsl/modes.hpp>

#include <array>
#include <concepts>
#include <cstddef>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>

namespace wsl::inline WSL_DEFAULTS::measure_theory
{
    // Composante pondérée : w μ.
    template <measure M>
    struct weighted
    {
        double weight;
        M component;

        constexpr weighted(double w, M const& m) : weight(w), component(m) {}
        friend constexpr bool operator==(weighted const&, weighted const&) = default;
    };

    template <measure M0, measure... M>
        requires(std::same_as<typename M0::value_type, typename M::value_type> && ...)
    class weighted_sum_measure
    {
        static constexpr std::size_t n = 1 + sizeof...(M);
        // La même référence, sans état (donc la même mesure) : sinon, rien ne prouve à la compilation
        // que deux références de même type sont égales.
        static constexpr bool same_reference = (std::same_as<reference_measure_t<M0>, reference_measure_t<M>> && ...) && std::is_empty_v<reference_measure_t<M0>>;

    public:
        using value_type = typename M0::value_type;

        constexpr explicit weighted_sum_measure(weighted<M0> const& c0, weighted<M> const&... c) : ms_(c0.component, c.component...), w_{c0.weight, c.weight...}
        {
            for (double const w : w_)
                if (!(w >= 0) || !detail::rd::is_finite(w))
                    throw std::domain_error("wsl::measure_theory::weighted_sum : les poids doivent être >= 0, finis");
        }

        static constexpr std::size_t size() noexcept { return n; }
        constexpr double weight(std::size_t i) const noexcept { return w_[i]; }
        template <std::size_t I>
        constexpr auto const& component() const noexcept { return std::get<I>(ms_); }
        constexpr std::tuple<M0, M...> const& components() const noexcept { return ms_; }
        constexpr std::array<double, n> const& weights() const noexcept { return w_; }

        // La référence commune des composantes ; sinon Σ νᵢ, à poids 1 (décision 56 : μᵢ ≪ νᵢ ⇒
        // Σ wᵢμᵢ ≪ Σ νᵢ), sans densité pour l'instant.
        constexpr auto reference_measure() const
        {
            if constexpr (same_reference)
                return measure_theory::reference_measure(std::get<0>(ms_));
            else
                return std::apply([](auto const&... m) {
                    return weighted_sum_measure<reference_measure_t<M0>, reference_measure_t<M>...>(weighted(1.0, measure_theory::reference_measure(m))...);
                }, ms_);
        }

        constexpr double total_mass() const noexcept requires(has_total_mass<M0> && (has_total_mass<M> && ...))
        {
            return weighted_total([](auto const& m) { return double(measure_theory::total_mass(m)); });
        }
        constexpr double density(value_type const& x) const requires same_reference && has_density<M0> && (has_density<M> && ...)
        {
            return weighted_total([&x](auto const& m) { return double(measure_theory::density(m, x)); });
        }
        constexpr double pdf(value_type const& x) const
            requires requires(M0 const& m, value_type const& v) { m.pdf(v); } && (requires(M const& m, value_type const& v) { m.pdf(v); } && ...)
        {
            return weighted_total([&x](auto const& m) { return double(m.pdf(x)); });
        }
        constexpr double pmf(value_type const& x) const
            requires requires(M0 const& m, value_type const& v) { m.pmf(v); } && (requires(M const& m, value_type const& v) { m.pmf(v); } && ...)
        {
            return weighted_total([&x](auto const& m) { return double(m.pmf(x)); });
        }
        // Σ wᵢ μᵢ(]−∞, x]) et Σ wᵢ μᵢ(]x, +∞[).
        constexpr double cdf(value_type const& x) const
            requires requires(M0 const& m, value_type const& v) { m.cdf(v); } && (requires(M const& m, value_type const& v) { m.cdf(v); } && ...)
        {
            return weighted_total([&x](auto const& m) { return double(m.cdf(x)); });
        }
        constexpr double ccdf(value_type const& x) const
            requires requires(M0 const& m, value_type const& v) { m.ccdf(v); } && (requires(M const& m, value_type const& v) { m.ccdf(v); } && ...)
        {
            return weighted_total([&x](auto const& m) { return double(m.ccdf(x)); });
        }

        friend constexpr bool operator==(weighted_sum_measure const&, weighted_sum_measure const&) = default;

    private:
        // Σ wᵢ f(μᵢ) : produits sans erreur, somme en double-double, un arrondi (infinis et NaN propagés).
        template <class F>
        constexpr double weighted_total(F f) const
        {
            detail::rd::sd::double_double s{0.0, 0.0};
            double special = 0;
            bool infinite = false;
            std::size_t i = 0;
            std::apply([&](auto const&... m) {
                auto const step = [&](double v) {
                    double const w = w_[i++];
                    if (w == 0)
                        return;
                    if (!detail::rd::is_finite(v))
                    {
                        infinite = true;
                        special = special == 0 || v != v ? v : special + v;
                    }
                    else
                        s = detail::rd::sum(s, detail::rd::product(w, v));
                };
                (step(f(m)), ...);
            }, ms_);
            return infinite ? special : s.hi + s.lo;
        }

        std::tuple<M0, M...> ms_;
        std::array<double, n> w_;
    };

    namespace detail::cpo
    {
        struct weighted_sum_fn
        {
            template <class M0, class... M>
            constexpr weighted_sum_measure<M0, M...> operator()(weighted<M0> const& c0, weighted<M> const&... c) const
            {
                return weighted_sum_measure<M0, M...>(c0, c...);
            }
        };
    }
    inline namespace operations
    {
        inline constexpr detail::cpo::weighted_sum_fn weighted_sum{};
    }
}
