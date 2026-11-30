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
// multivariée sur les mêmes points. Théorie de la mesure (décision 56) : densité Π et
// log-densité Σ, lues sur les composantes ; support : le pavé des supports. Produits arrondis une
// fois (à l'échelle), sommes en double-double. Pour des lois, la répartition et la survie jointes,
// les moments, l'entropie et le tirage (chaque composante dans l'ordre) viennent de
// wsl::probability, par l'extension de son domaine.

#include <wsl/measure_theory/detail/construction.hpp>
#include <wsl/measure_theory/measure.hpp>
#include <wsl/measure_theory/tensor_power.hpp>
#include <wsl/modes.hpp>

#include <array>
#include <concepts>
#include <cstddef>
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
    class product_measure : public detail::domain_extension<product_measure<M...>, M...>
    {
        using index = std::index_sequence_for<M...>;

    public:
        using value_type = detail::point_of<typename M::value_type...>;

        constexpr explicit product_measure(M const&... m) : ms_(m...) {}

        static constexpr std::size_t size() noexcept { return sizeof...(M); }
        template <std::size_t I>
        constexpr auto const& component() const noexcept { return std::get<I>(ms_); }
        constexpr std::tuple<M...> const& components() const noexcept { return ms_; }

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

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double density(value_type const& x, Mode...) const requires(has_density<M> && ...)
        {
            return multiply(x, [](auto const& m, auto const& v) { return double(measure_theory::density(m, v, approximate)); });
        }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double log_density(value_type const& x, Mode...) const requires(has_log_density<M> && ...)
        {
            return add_up(x, [](auto const& m, auto const& v) { return double(measure_theory::log_density(m, v, approximate)); });
        }
        // Le pavé des supports (intervalle du modèle de la première composante).
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr auto support(Mode...) const requires(requires(M const& m) { m.support().lower; m.support().upper; } && ...)
        {
            using I = detail::rebind_interval_t<std::remove_cvref_t<decltype(std::get<0>(ms_).support())>, value_type>;
            return std::apply([](auto const&... m) { return I{value_type{m.support().lower...}, value_type{m.support().upper...}}; }, ms_);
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
