#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>

// Loi d'Erlang : somme de k exponentielles indépendantes de taux λ, gamma(k, λ) à forme
// entière.
//
//   wsl::probability::laws::erlang E({.rate = 2, .shape = 3});   E.cdf(1.0); E.quantile(0.5); E(g);
//
// Fonctions : celles de wsl::probability::laws::gamma (sous 0,5 ulp). Tirage **exact** : somme paresseuse de k
// exponentielles exactes, arrondie correctement (detail/lazy_sum.hpp) ; coût O(k).

#include <wsl/probability/laws/basic.hpp>
#include <wsl/probability/detail/lazy_sum.hpp>
#include <wsl/probability/laws/gamma.hpp>
#include <wsl/probability/law.hpp>

#include <cstdint>
#include <random>
#include <stdexcept>

namespace wsl::inline WSL_DEFAULTS::probability::laws
{
    template <law_real T = double>
    class erlang : public law_interface
    {
    public:
        using value_type = T;
        static constexpr exactness sampling = exactness::exact;

        // Intensité .rate ou échelle .scale, comme gamma (exactes toutes deux).
        struct parameters
        {
            std::optional<random::ratio> rate = std::nullopt, scale = std::nullopt;
            std::int64_t shape;
        };
        using param_type = parameters;
        constexpr param_type param() const
        {
            auto const [r, s] = detail::parameters_of(g_.exact_rate());
            return {.rate = r, .scale = s, .shape = k_};
        }

        constexpr erlang(parameters p) : k_(p.shape), g_(check(p))
        {
        }

        constexpr std::int64_t shape() const noexcept { return k_; }
        constexpr T rate() const noexcept { return g_.rate(); }
        constexpr T scale() const noexcept { return g_.scale(); }
        constexpr gamma<T> const& as_gamma() const noexcept { return g_; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr interval<T> support(Mode...) const noexcept { return g_.support(); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T mean(Mode...) const noexcept { return g_.mean(wsl::approximate); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T variance(Mode...) const noexcept { return g_.variance(wsl::approximate); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T mode(Mode...) const noexcept { return g_.mode(wsl::approximate); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T skewness(Mode...) const noexcept { return g_.skewness(wsl::approximate); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T excess_kurtosis(Mode...) const noexcept { return g_.excess_kurtosis(wsl::approximate); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T entropy(Mode...) const noexcept { return g_.entropy(wsl::approximate); }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T pdf(T x, Mode...) const noexcept { auto const& E = *this; return wsl::probability::pdf(E.g_, x, wsl::approximate); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T log_pdf(T x, Mode...) const noexcept { auto const& E = *this; return wsl::probability::log_pdf(E.g_, x, wsl::approximate); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T cdf(T x, Mode...) const noexcept { auto const& E = *this; return wsl::probability::cdf(E.g_, x, wsl::approximate); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T ccdf(T x, Mode...) const noexcept { auto const& E = *this; return wsl::probability::ccdf(E.g_, x, wsl::approximate); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T quantile(double p, Mode...) const { auto const& E = *this; return wsl::probability::quantile(E.g_, p, wsl::approximate); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T cquantile(double q, Mode...) const { auto const& E = *this; return wsl::probability::cquantile(E.g_, q, wsl::approximate); }

        template <std::uniform_random_bit_generator G>
        constexpr T sample(G& g) const
        {
            auto const& E = *this;
            auto const [r, sc] = detail::parameters_of(E.g_.exact_rate());
            exponential<double> const e({.rate = r, .scale = sc});
            double const r0 = e.exact_rate().as_double();
            detail::lazy_sum s(std::vector<double>{r0 != 0 ? r0 : e.exact_rate().sampling_factors().divisor});
            for (std::int64_t i = 0; i < E.k_; ++i)
                s.add(detail::lazy_sample(e, g), g);
            return s.template rounded<T>(g, {}, {}, 0, detail::to_dyadic(1.0));
        }
        template <std::uniform_random_bit_generator G>
        constexpr T sample(G& g, approximate_t) const
        {
            auto const& E = *this;
            return detail::native_sample(E.g_, g);
        }

        friend constexpr bool operator==(erlang const& a, erlang const& b) noexcept { return a.k_ == b.k_ && a.g_ == b.g_; }

    private:
        static constexpr gamma<T> check(parameters const& p)
        {
            if (p.shape <= 0 || p.shape > (std::int64_t{1} << 53))
                throw std::domain_error("wsl::probability::laws::erlang : il faut 1 <= shape <= 2^53");
            return gamma<T>({.rate = p.rate, .scale = p.scale, .shape = static_cast<T>(p.shape)});
        }

        std::int64_t k_;
        gamma<T> g_;
    };
}
