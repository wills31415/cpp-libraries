#pragma once

// Puissance tensorielle μ^⊗n (design/interfaces.md, décisions 53 et 55) : le produit de n
// copies d'une même mesure, sur les points de ℝⁿ (ou de Eⁿ) ; pour une loi de probabilité, la
// loi de n tirages indépendants.
//
//   auto L3 = meas::tensor_power<3>(meas::lebesgue);      // λ³, points std::array<double, 3>
//   auto Ln = meas::tensor_power(meas::lebesgue, n);      // λⁿ, points std::vector<double>
//   auto X = meas::tensor_power<3>(laws::normal<>{});     // N(0, 1)^⊗3
//   X(g); meas::density(X, {0.1, 0.2, 0.3}); X.mean();     // tirés dans l'ordre des coordonnées
//
// Dimension fixée dans le type (rien n'est stocké), ou lue à l'exécution et portée par l'objet,
// comme std::span (décision 55). Les capacités de μ se propagent (décision 54, par ses membres) :
// mesure de référence ν^⊗n ; densité Π et log-densité Σ (pdf, pmf et leurs logarithmes
// de même) ; répartition jointe P(X₁ <= x₁, …) et survie jointe P(X₁ > x₁, …) : produits ;
// moyenne, variance : vecteurs ; entropie n·H ; support : le pavé des supports ; tirage : n
// tirages de μ dans l'ordre, exact si celui de μ l'est. Produits arrondis une fois (à
// l'échelle : ni débordement ni sous-normal intermédiaire), sommes en double-double. Un point
// d'une autre dimension (dimension lue à l'exécution) est hors de l'espace : densité 0,
// log-densité −∞, répartition et survie NaN.

#include <wsl/measure_theory/detail/construction.hpp>
#include <wsl/measure_theory/detail/points.hpp>
#include <wsl/measure_theory/measure.hpp>
#include <wsl/modes.hpp>

#include <cstddef>
#include <limits>
#include <random>
#include <span>
#include <type_traits>

namespace wsl::inline WSL_DEFAULTS::measure_theory
{
    template <measure M, std::size_t N = std::dynamic_extent>
    class tensor_power_measure : public detail::sampling_base<M>, public detail::sampling_interface, public detail::extent<N>
    {
        using V = typename M::value_type;

    public:
        using value_type = detail::vector_of<V, N>;

        constexpr explicit tensor_power_measure(M const& m) requires(N != std::dynamic_extent) : m_(m) {}
        constexpr tensor_power_measure(M const& m, std::size_t n) requires(N == std::dynamic_extent) : detail::extent<N>(n), m_(m) {}

        constexpr M const& base() const noexcept { return m_; }
        using detail::extent<N>::dimension;

        constexpr auto reference_measure() const
        {
            if constexpr (N == std::dynamic_extent)
                return tensor_power_measure<reference_measure_t<M>, N>(measure_theory::reference_measure(m_), dimension());
            else
                return tensor_power_measure<reference_measure_t<M>, N>(measure_theory::reference_measure(m_));
        }

        constexpr double density(value_type const& x) const requires has_density<M>
        {
            return product(x, [](M const& m, V const& v) { return double(measure_theory::density(m, v)); });
        }
        constexpr double log_density(value_type const& x) const requires has_log_density<M>
        {
            return total(x, [](M const& m, V const& v) { return double(measure_theory::log_density(m, v)); });
        }
        constexpr double pdf(value_type const& x) const requires requires(M const& m, V const& v) { m.pdf(v); }
        {
            return product(x, [](M const& m, V const& v) { return double(m.pdf(v)); });
        }
        constexpr double log_pdf(value_type const& x) const requires requires(M const& m, V const& v) { m.log_pdf(v); }
        {
            return total(x, [](M const& m, V const& v) { return double(m.log_pdf(v)); });
        }
        constexpr double pmf(value_type const& x) const requires requires(M const& m, V const& v) { m.pmf(v); }
        {
            return product(x, [](M const& m, V const& v) { return double(m.pmf(v)); });
        }
        constexpr double log_pmf(value_type const& x) const requires requires(M const& m, V const& v) { m.log_pmf(v); }
        {
            return total(x, [](M const& m, V const& v) { return double(m.log_pmf(v)); });
        }
        // P(X₁ <= x₁, …, Xₙ <= xₙ)
        constexpr double cdf(value_type const& x) const requires requires(M const& m, V const& v) { m.cdf(v); }
        {
            return x.size() != dimension() ? std::numeric_limits<double>::quiet_NaN()
                                           : product(x, [](M const& m, V const& v) { return double(m.cdf(v)); });
        }
        // P(X₁ > x₁, …, Xₙ > xₙ)
        constexpr double ccdf(value_type const& x) const requires requires(M const& m, V const& v) { m.ccdf(v); }
        {
            return x.size() != dimension() ? std::numeric_limits<double>::quiet_NaN()
                                           : product(x, [](M const& m, V const& v) { return double(m.ccdf(v)); });
        }

        constexpr auto mean() const requires requires(M const& m) { m.mean(); } { return repeated(m_.mean()); }
        constexpr auto variance() const requires requires(M const& m) { m.variance(); } { return repeated(m_.variance()); }
        // n·H, arrondi une fois.
        constexpr auto entropy() const requires requires(M const& m) { m.entropy(); }
        {
            using R = decltype(m_.entropy());
            return static_cast<R>(double(dimension()) * double(m_.entropy()));
        }
        // Le pavé des supports.
        constexpr auto support() const requires requires(M const& m) { m.support().lower; m.support().upper; }
        {
            auto const s = m_.support();
            return detail::rebind_interval_t<std::remove_cvref_t<decltype(s)>, value_type>{repeated(s.lower), repeated(s.upper)};
        }

        // n tirages de μ, dans l'ordre des coordonnées.
        template <std::uniform_random_bit_generator G>
            requires detail::samplable<M, G>
        constexpr value_type sample(G& g) const
        {
            auto x = detail::make_vector<V, N>(dimension());
            for (auto& v : x)
                v = m_.sample(g);
            return x;
        }
        template <std::uniform_random_bit_generator G>
            requires detail::samplable<M, G>
        constexpr value_type sample(G& g, approximate_t) const
        {
            auto x = detail::make_vector<V, N>(dimension());
            for (auto& v : x)
                v = detail::approximate_sample(m_, g);
            return x;
        }

        friend constexpr bool operator==(tensor_power_measure const&, tensor_power_measure const&) = default;

    private:
        template <class T>
        constexpr detail::vector_of<T, N> repeated(T const& v) const
        {
            auto x = detail::make_vector<T, N>(dimension());
            for (auto& c : x)
                c = v;
            return x;
        }
        template <class F>
        constexpr double product(value_type const& x, F f) const
        {
            if (x.size() != dimension())
                return 0;
            detail::scaled_product p;
            for (V const& v : x)
                p.add(f(m_, v));
            return p.result();
        }
        template <class F>
        constexpr double total(value_type const& x, F f) const
        {
            if (x.size() != dimension())
                return -std::numeric_limits<double>::infinity();
            detail::compensated_sum s;
            for (V const& v : x)
                s.add(f(m_, v));
            return s.result();
        }

        M m_;
    };

    // μ^⊗N (dimension fixée) ou μ^⊗n (lue à l'exécution).
    template <std::size_t N, measure M>
        requires(N != std::dynamic_extent)
    constexpr tensor_power_measure<M, N> tensor_power(M const& m)
    {
        return tensor_power_measure<M, N>(m);
    }
    template <measure M>
    constexpr tensor_power_measure<M> tensor_power(M const& m, std::size_t n)
    {
        return tensor_power_measure<M>(m, n);
    }
}
