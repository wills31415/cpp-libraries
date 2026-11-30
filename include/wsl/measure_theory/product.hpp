#pragma once

// Mesure produit μ₁ ⊗ … ⊗ μₙ (design/interfaces.md, décisions 39 et 53) ; pour des lois de
// probabilité, la loi jointe de variables indépendantes.
//
//   auto J = meas::product(laws::normal<>{}, laws::exponential({.rate = 2.0}));
//   auto [x, y] = J(g);                          // tirés dans cet ordre
//   meas::density(J, {0.5, 1.0}); J.cdf({0.0, 1.0}); J.mean(); J.entropy();
//   meas::product(meas::lebesgue, meas::counting_measure<int>{})   // λ ⊗ comptage, sans tirage
//
// Points (décision 53, point 5) : produit homogène (mêmes types de points) → std::array,
// hétérogène → std::tuple. Mesure de référence : le produit des références ; ν^⊗n
// (tensor_power) quand toutes sont la même mesure sans état, la même que celle d'une loi
// multivariée sur les mêmes points. Capacités propagées par les membres des composantes
// (décision 54) : densité Π et log-densité Σ (pdf, pmf et leurs logarithmes de même, quand
// toutes les composantes les ont) ; répartition jointe P(X₁ <= x₁, …) et survie jointe
// P(X₁ > x₁, …) : produits ; moyenne, variance : composante par composante ; entropie : somme ;
// support : le pavé des supports ; tirage : chaque composante dans l'ordre, exact si chacune
// l'est. Produits arrondis une fois (à l'échelle), sommes en double-double.

#include <wsl/measure_theory/detail/construction.hpp>
#include <wsl/measure_theory/measure.hpp>
#include <wsl/measure_theory/tensor_power.hpp>
#include <wsl/modes.hpp>

#include <array>
#include <concepts>
#include <cstddef>
#include <random>
#include <tuple>
#include <type_traits>
#include <utility>

namespace wsl::inline WSL_DEFAULTS::measure_theory
{
    namespace detail
    {
        // std::array si tous les types sont les mêmes, std::tuple sinon.
        template <class... T>
        struct point_of_impl
        {
            using type = std::tuple<T...>;
        };
        template <class T0, class... T>
            requires(std::same_as<T0, T> && ...)
        struct point_of_impl<T0, T...>
        {
            using type = std::array<T0, 1 + sizeof...(T)>;
        };
        template <class... T>
        using point_of = typename point_of_impl<T...>::type;

        template <class... T>
        constexpr point_of<T...> make_point(T const&... t)
        {
            return point_of<T...>{t...};
        }
    }

    template <measure... M>
        requires(sizeof...(M) >= 1)
    class product_measure : public detail::sampling_base<M...>, public detail::sampling_interface
    {
        using index = std::index_sequence_for<M...>;

    public:
        using value_type = detail::point_of<typename M::value_type...>;

        constexpr explicit product_measure(M const&... m) : ms_(m...) {}

        static constexpr std::size_t size() noexcept { return sizeof...(M); }
        template <std::size_t I>
        constexpr auto const& component() const noexcept { return std::get<I>(ms_); }

        // ν₁ ⊗ … ⊗ νₙ ; ν^⊗n si toutes les références sont la même mesure sans état.
        constexpr auto reference_measure() const
        {
            return std::apply([](auto const& m0, auto const&... m) {
                using R0 = reference_measure_t<std::remove_cvref_t<decltype(m0)>>;
                if constexpr ((std::same_as<reference_measure_t<M>, R0> && ...) && std::is_empty_v<R0>)
                    return measure_theory::tensor_power<sizeof...(M)>(measure_theory::reference_measure(m0));
                else
                    return product_measure<reference_measure_t<M>...>(measure_theory::reference_measure(m0), measure_theory::reference_measure(m)...);
            }, ms_);
        }

        constexpr double density(value_type const& x) const requires(has_density<M> && ...)
        {
            return multiply(x, [](auto const& m, auto const& v) { return double(measure_theory::density(m, v)); });
        }
        constexpr double log_density(value_type const& x) const requires(has_log_density<M> && ...)
        {
            return add_up(x, [](auto const& m, auto const& v) { return double(measure_theory::log_density(m, v)); });
        }
        constexpr double pdf(value_type const& x) const requires(requires(M const& m, typename M::value_type const& v) { m.pdf(v); } && ...)
        {
            return multiply(x, [](auto const& m, auto const& v) { return double(m.pdf(v)); });
        }
        constexpr double log_pdf(value_type const& x) const requires(requires(M const& m, typename M::value_type const& v) { m.log_pdf(v); } && ...)
        {
            return add_up(x, [](auto const& m, auto const& v) { return double(m.log_pdf(v)); });
        }
        constexpr double pmf(value_type const& x) const requires(requires(M const& m, typename M::value_type const& v) { m.pmf(v); } && ...)
        {
            return multiply(x, [](auto const& m, auto const& v) { return double(m.pmf(v)); });
        }
        constexpr double log_pmf(value_type const& x) const requires(requires(M const& m, typename M::value_type const& v) { m.log_pmf(v); } && ...)
        {
            return add_up(x, [](auto const& m, auto const& v) { return double(m.log_pmf(v)); });
        }
        // P(X₁ <= x₁, …, Xₙ <= xₙ)
        constexpr double cdf(value_type const& x) const requires(requires(M const& m, typename M::value_type const& v) { m.cdf(v); } && ...)
        {
            return multiply(x, [](auto const& m, auto const& v) { return double(m.cdf(v)); });
        }
        // P(X₁ > x₁, …, Xₙ > xₙ)
        constexpr double ccdf(value_type const& x) const requires(requires(M const& m, typename M::value_type const& v) { m.ccdf(v); } && ...)
        {
            return multiply(x, [](auto const& m, auto const& v) { return double(m.ccdf(v)); });
        }

        constexpr auto mean() const requires(requires(M const& m) { m.mean(); } && ...)
        {
            return std::apply([](auto const&... m) { return detail::make_point(m.mean()...); }, ms_);
        }
        constexpr auto variance() const requires(requires(M const& m) { m.variance(); } && ...)
        {
            return std::apply([](auto const&... m) { return detail::make_point(m.variance()...); }, ms_);
        }
        // Σ H(μᵢ), en double-double ; type commun des entropies des composantes.
        constexpr auto entropy() const requires(requires(M const& m) { m.entropy(); } && ...)
        {
            using R = std::common_type_t<decltype(std::declval<M const&>().entropy())...>;
            detail::compensated_sum s;
            std::apply([&](auto const&... m) { (s.add(double(m.entropy())), ...); }, ms_);
            return static_cast<R>(s.result());
        }
        // Le pavé des supports (intervalle du modèle de la première composante).
        constexpr auto support() const requires(requires(M const& m) { m.support().lower; m.support().upper; } && ...)
        {
            using I = detail::rebind_interval_t<std::remove_cvref_t<decltype(std::get<0>(ms_).support())>, value_type>;
            return std::apply([](auto const&... m) { return I{value_type{m.support().lower...}, value_type{m.support().upper...}}; }, ms_);
        }

        // Chaque composante, dans l'ordre (accolades : ordre d'évaluation garanti).
        template <std::uniform_random_bit_generator G>
            requires(detail::samplable<M, G> && ...)
        constexpr value_type sample(G& g) const
        {
            return std::apply([&g](auto const&... m) { return value_type{m.sample(g)...}; }, ms_);
        }
        template <std::uniform_random_bit_generator G>
            requires(detail::samplable<M, G> && ...)
        constexpr value_type sample(G& g, approximate_t) const
        {
            return std::apply([&g](auto const&... m) { return value_type{detail::approximate_sample(m, g)...}; }, ms_);
        }

        friend constexpr bool operator==(product_measure const&, product_measure const&) = default;

    private:
        template <class F>
        constexpr double multiply(value_type const& x, F f) const
        {
            detail::scaled_product p;
            [&]<std::size_t... I>(std::index_sequence<I...>) { (p.add(f(std::get<I>(ms_), std::get<I>(x))), ...); }(index{});
            return p.result();
        }
        template <class F>
        constexpr double add_up(value_type const& x, F f) const
        {
            detail::compensated_sum s;
            [&]<std::size_t... I>(std::index_sequence<I...>) { (s.add(f(std::get<I>(ms_), std::get<I>(x))), ...); }(index{});
            return s.result();
        }

        std::tuple<M...> ms_;
    };

    namespace detail::cpo
    {
        struct product_fn
        {
            template <measure... M>
                requires(sizeof...(M) >= 1)
            constexpr product_measure<M...> operator()(M const&... m) const
            {
                return product_measure<M...>(m...);
            }
        };
    }
    inline namespace operations
    {
        inline constexpr detail::cpo::product_fn product{};
    }
}
