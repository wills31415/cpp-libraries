#pragma once

// Le concept de mesure et ses objets-fonctions (design/interfaces.md, décisions 53 à 55).
//
// Une mesure est un type qui déclare :
//   - value_type : le type de ses points ;
//   - reference_measure() : sa mesure de référence ν (meas::lebesgue, comptage, surface de la
//     sphère…), par rapport à laquelle density est la dérivée de Radon–Nikodym dμ/dν ; une
//     mesure de référence est sa propre référence.
// Tout le reste est une capacité, détectée sur les membres (décision 54), avec les étiquettes de
// mode (décision 57 : densité exacte pour une mesure de référence, approchée pour une construction) :
//   - density(x), log_density(x) : dμ/dν et son logarithme ;
//   - total_mass() : μ(E) ;
//   - pour une mesure de probabilité, le protocole de tirage de wsl::probability (sample(g),
//     sampling), que les constructions propagent sans le nommer.
//
//   meas::reference_measure(N)          // meas::lebesgue_measure<double>
//   meas::density(N, 0.5)               // dN/dλ en 0,5
//   meas::measure<laws::normal<>>       // vrai

#include <wsl/modes.hpp>

#include <concepts>
#include <type_traits>
#include <utility>

namespace wsl::inline WSL_DEFAULTS::measure_theory
{
    namespace detail::cpo
    {
// Le membre de la mesure (décision 54 : pas de fonction libre).
#define WSL_MEAS_MEMBER(name)                                                                        \
        struct name##_fn                                                                             \
        {                                                                                            \
            template <class M>                                                                       \
                requires requires(M const& m) { m.name(); }                                          \
            constexpr auto operator()(M const& m) const noexcept(noexcept(m.name()))                 \
            {                                                                                        \
                return m.name();                                                                     \
            }                                                                                        \
        };
// Opération en un point : l'argument est un value_type (listes entre accolades acceptées),
// suivi des étiquettes de mode, transmises au membre (décision 57).
#define WSL_MEAS_POINT(name)                                                                         \
        struct name##_fn                                                                             \
        {                                                                                            \
            template <class M, class... Mode>                                                        \
                requires mode_set<Mode...> && requires(M const& m, typename M::value_type const& x) { m.name(x, Mode{}...); } \
            constexpr auto operator()(M const& m, typename M::value_type const& x, Mode... mode) const \
            {                                                                                        \
                return m.name(x, mode...);                                                           \
            }                                                                                        \
        };
        WSL_MEAS_MEMBER(reference_measure)
        WSL_MEAS_MEMBER(total_mass)
        WSL_MEAS_POINT(density)
        WSL_MEAS_POINT(log_density)
#undef WSL_MEAS_MEMBER
#undef WSL_MEAS_POINT
    }

    // Objets-fonctions (espace inline : pas de conflit avec les membres des mesures).
    inline namespace operations
    {
        inline constexpr detail::cpo::reference_measure_fn reference_measure{};
        inline constexpr detail::cpo::total_mass_fn total_mass{};
        inline constexpr detail::cpo::density_fn density{};
        inline constexpr detail::cpo::log_density_fn log_density{};
    }

    template <class M>
    using reference_measure_t = std::remove_cvref_t<decltype(measure_theory::reference_measure(std::declval<M const&>()))>;

    // Un espace de points et une mesure de référence sur le même espace.
    template <class M>
    concept measure = requires(M const& m) {
        typename M::value_type;
        measure_theory::reference_measure(m);
    } && std::same_as<typename reference_measure_t<M>::value_type, typename M::value_type>;

    template <class M>
    concept has_density = measure<M> && requires(M const& m, typename M::value_type const& x) { measure_theory::density(m, x, approximate); };
    template <class M>
    concept has_log_density = measure<M> && requires(M const& m, typename M::value_type const& x) { measure_theory::log_density(m, x, approximate); };
    template <class M>
    concept has_total_mass = measure<M> && requires(M const& m) { measure_theory::total_mass(m); };
}
