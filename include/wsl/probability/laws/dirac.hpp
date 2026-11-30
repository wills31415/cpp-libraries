#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>

// Loi de Dirac (loi dégénérée) δₓ (design/interfaces.md, décision 56) : la mesure de Dirac de
// measure_theory lue dans le contexte des probabilités, une seule définition
// (meas::dirac_measure<T, proba::domain>).
//
//   laws::dirac<> D({.point = 2.0});      // <> : un alias (le contexte d'une mesure de meas)
//   D(g);                 // 2, tirage exact, aucun mot consommé sur le moteur
//   D.pmf(2.0); D.cdf(x); D.quantile(p); D.mean(); D.variance();   // 1 ; 1{x >= 2} ; 2 ; 2 ; 0
//   meas::reference_measure(D)   // la mesure de Dirac δ₂
//   proba::mixture(meas::weighted(0.3, laws::dirac<>({.point = 0.0})), meas::weighted(0.7, G))   // gonflée en zéro
//
// Répartition 1{x >= a}, survie 1{x < a} ; quantiles a ; moyenne, médiane, mode a ; variance et
// entropie 0 ; support [a, a]. Toutes exactes (décision 57) : wsl::exact accepté.

#include <wsl/measure_theory/reference_measures.hpp>
#include <wsl/probability/law.hpp>

#include <stdexcept>
#include <type_traits>

namespace wsl::inline WSL_DEFAULTS::probability
{
    namespace laws
    {
        template <class T = double>
        using dirac = measure_theory::dirac_measure<T, domain>;
    }

    namespace detail::rules
    {
        template <class T>
        struct sampling_of<mt::dirac_measure<T, domain>>
        {
            static constexpr exactness value = exactness::exact;
        };

        template <class T>
        struct leaf<mt::dirac_measure<T, domain>>
        {
            using D = mt::dirac_measure<T, domain>;
            using moment = std::conditional_t<std::is_floating_point_v<T>, T, double>;

            template <class G, class F>
            static constexpr T draw(D const& d, G&, F) { return d.point(); }
            template <class... Mode>
                requires mode_set<Mode...>
            static constexpr double cdf(D const& d, T const& x, Mode...) { return x >= d.point() ? 1.0 : 0.0; }
            template <class... Mode>
                requires mode_set<Mode...>
            static constexpr double ccdf(D const& d, T const& x, Mode...) { return x >= d.point() ? 0.0 : 1.0; }
            template <class... Mode>
                requires mode_set<Mode...>
            static constexpr T quantile(D const& d, double p, Mode...)
            {
                if (!(p >= 0 && p <= 1))
                    throw std::domain_error("wsl::probability::quantile : p doit être dans [0, 1]");
                return d.point();
            }
            template <class... Mode>
                requires mode_set<Mode...>
            static constexpr T cquantile(D const& d, double q, Mode...)
            {
                if (!(q >= 0 && q <= 1))
                    throw std::domain_error("wsl::probability::cquantile : q doit être dans [0, 1]");
                return d.point();
            }
            template <class... Mode>
                requires mode_set<Mode...>
            static constexpr moment mean(D const& d, Mode...) requires std::is_arithmetic_v<T> { return static_cast<moment>(d.point()); }
            template <class... Mode>
                requires mode_set<Mode...>
            static constexpr moment variance(D const&, Mode...) requires std::is_arithmetic_v<T> { return moment(0); }
            template <class... Mode>
                requires mode_set<Mode...>
            static constexpr T median(D const& d, Mode...) { return d.point(); }
            template <class... Mode>
                requires mode_set<Mode...>
            static constexpr T mode(D const& d, Mode...) { return d.point(); }
            template <class... Mode>
                requires mode_set<Mode...>
            static constexpr double entropy(D const&, Mode...) { return 0; }
            template <class... Mode>
                requires mode_set<Mode...>
            static constexpr interval<T> support(D const& d, Mode...) { return {d.point(), d.point()}; }
        };
    }
}
