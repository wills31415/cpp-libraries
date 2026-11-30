#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>

// Le concept de loi de probabilité (voir design/random.md §4.3 et design/interfaces.md, décisions 8).
//
// Une loi est un type qui déclare :
//   - value_type : le type des valeurs tirées ;
//   - sampling   : l'exactitude de son tirage par défaut (exact ou approximate) ;
//   - support()  : l'intervalle [lower, upper] des valeurs possibles, quand il a un
//                  sens (has_support : pas pour les objets combinatoires) ;
//   - sa mesure de référence (reference_measure() : meas::lebesgue, comptage…), par rapport
//     à laquelle density est la dérivée de Radon–Nikodym dP/dν (décision 55 : déduite par
//     law_interface de pmf, ou de pdf sur un réel ; déclarée sinon) ;
//   - ses constantes, quand elles existent : mean(), variance(), skewness(),
//     excess_kurtosis(), entropy(), median(), mode() ;
//   - ses opérations : sample, density / log_density (pdf / log_pdf pour Lebesgue,
//     pmf / log_pmf pour le comptage), cdf, ccdf (survie, 1 − cdf calculée sans
//     annulation), quantile, cquantile (quantile de survie : x tel que P(X > x) = q).
//
// Toutes s'appellent par les objets-fonctions de wsl::random — X.pdf(x),
// wsl::probability::mean(X), X(g) —, qui prennent le membre de la loi
// (X.pdf(x), X.mean(), X.sample(g)) ou, à défaut, une fonction libre trouvée par ADL (lois
// tierces). Les lois qui héritent de law_interface ont en plus X(g), X(g, wsl::approximate),
// X(n, g), X.density(x).
//
// Ce qui n'existe pas mathématiquement — l'espérance d'une loi de Cauchy — ou
// n'est pas implémenté n'est pas déclaré : l'appel ne compile pas, et les
// concepts has_mean, has_cdf… permettent de le tester.

#include <wsl/random/uniform.hpp>

#include <concepts>
#include <cstddef>
#include <random>
#include <type_traits>
#include <utility>
#include <vector>

namespace wsl::inline WSL_DEFAULTS::probability
{
    enum class exactness
    {
        exact,          // valeur rendue : l'arrondi (règle documentée) d'un réel tiré exactement selon la loi
        approximate     // algorithme classique, erreur documentée ; toujours bit-exact
    };

    // Plus d'étiquette fast : le tirage approché est le défaut, wsl::exact demande le tirage exact
    // (design/interfaces.md, décisions 24 à 27).

    // Intervalle fermé [lower, upper] (bornes éventuellement infinies).
    template <class T>
    struct interval
    {
        T lower, upper;
        friend constexpr bool operator==(interval const&, interval const&) = default;
    };

    template <class L>
    concept probability_law = requires {
        typename L::value_type;
        { L::sampling } -> std::convertible_to<exactness>;
    };

    // Mesures de référence : dans wsl::measure_theory (<wsl/measure_theory/reference_measures>).

    namespace detail::cpo
    {
        // Pilules empoisonnées : l'appel non qualifié ne trouve que les fonctions de la loi (ADL).
        void pdf() = delete;
        void log_pdf() = delete;
        void pmf() = delete;
        void log_pmf() = delete;
        void cdf() = delete;
        void ccdf() = delete;
        void quantile() = delete;
        void cquantile() = delete;
        void sample() = delete;
        void mean() = delete;
        void variance() = delete;
        void skewness() = delete;
        void excess_kurtosis() = delete;
        void entropy() = delete;
        void median() = delete;
        void mode() = delete;
        void support() = delete;

// Le membre de la loi s'il existe, sinon la fonction libre trouvée par ADL.
#define WSL_RANDOM_OPERATION(name)                                                                   \
        struct name##_fn                                                                             \
        {                                                                                            \
            template <class L, class... A>                                                           \
                requires requires(L const& law, A&&... a) { law.name(std::forward<A>(a)...); }       \
                         || requires(L const& law, A&&... a) { name(law, std::forward<A>(a)...); }   \
            constexpr decltype(auto) operator()(L const& law, A&&... a) const                        \
            {                                                                                        \
                if constexpr (requires { law.name(std::forward<A>(a)...); })                          \
                    return law.name(std::forward<A>(a)...);                                          \
                else                                                                                 \
                    return name(law, std::forward<A>(a)...);                                         \
            }                                                                                        \
        };
// Opérations en un point de la loi : l'argument est un value_type (listes entre
// accolades et conversions acceptées, comme pour une fonction ordinaire), suivi des étiquettes de
// mode, transmises à la loi (décision 57).
#define WSL_RANDOM_POINT_OPERATION(name)                                                             \
        struct name##_fn                                                                             \
        {                                                                                            \
            template <class L, class... M>                                                           \
                requires mode_set<M...>                                                              \
                         && (requires(L const& law, typename L::value_type const& x) { law.name(x, M{}...); } \
                             || requires(L const& law, typename L::value_type const& x) { name(law, x, M{}...); }) \
            constexpr decltype(auto) operator()(L const& law, typename L::value_type const& x, M... m) const \
            {                                                                                        \
                if constexpr (requires { law.name(x, m...); })                                       \
                    return law.name(x, m...);                                                        \
                else                                                                                 \
                    return name(law, x, m...);                                                       \
            }                                                                                        \
        };
        WSL_RANDOM_POINT_OPERATION(pdf)
        WSL_RANDOM_POINT_OPERATION(log_pdf)
        WSL_RANDOM_POINT_OPERATION(pmf)
        WSL_RANDOM_POINT_OPERATION(log_pmf)
        WSL_RANDOM_POINT_OPERATION(cdf)
        WSL_RANDOM_POINT_OPERATION(ccdf)
#undef WSL_RANDOM_POINT_OPERATION
        WSL_RANDOM_OPERATION(quantile)
        WSL_RANDOM_OPERATION(cquantile)
        WSL_RANDOM_OPERATION(mean)
        WSL_RANDOM_OPERATION(variance)
        WSL_RANDOM_OPERATION(skewness)
        WSL_RANDOM_OPERATION(excess_kurtosis)
        WSL_RANDOM_OPERATION(entropy)
        WSL_RANDOM_OPERATION(median)
        WSL_RANDOM_OPERATION(mode)
        WSL_RANDOM_OPERATION(support)
#undef WSL_RANDOM_OPERATION

        // Le tirage natif d'une loi : law.sample(g) (exact pour une loi dont sampling vaut exact,
        // son seul tirage sinon). Les appels internes de la bibliothèque passent par lui, pour
        // qu'un tirage exact tire ses composantes exactement.
        struct native_sample_fn
        {
            template <class L, std::uniform_random_bit_generator G>
                requires requires(L const& law, G& g) { law.sample(g); } || requires(L const& law, G& g) { sample(law, g); }
            constexpr auto operator()(L const& law, G& g) const
            {
                if constexpr (requires { law.sample(g); })
                    return law.sample(g);
                else
                    return sample(law, g);
            }
        };

        // sample(X, g, M...) : le tirage dans le mode des étiquettes (décisions 24 à 27).
        // Approché par défaut : la variante approchée de la loi (law.sample(g, approximate)) si
        // elle en a une, sinon son tirage natif ; exact sur wsl::exact : le tirage natif, refusé à
        // la compilation pour une loi sans tirage exact (décision 25).
        // Reproductibilité : décision 51 (exact : mêmes bits partout).
        struct sample_fn;
    }
    namespace detail
    {
        inline constexpr cpo::native_sample_fn native_sample{};
    }
    namespace detail::cpo
    {
        struct sample_fn
        {
            template <class L, std::uniform_random_bit_generator G, class... M>
                requires mode_set<M...> && requires(native_sample_fn f, L const& law, G& g) { f(law, g); }
            constexpr auto operator()(L const& law, G& g, M...) const
            {
                if constexpr (std::same_as<algorithm_of<M...>, exact_t>)
                {
                    static_assert(L::sampling == exactness::exact,
                                  "wsl::probability : cette loi n'a pas de tirage exact (wsl::exact refusé, "
                                  "design/interfaces.md, décision 25)");
                    return native_sample_fn{}(law, g);
                }
                else if constexpr (requires { law.sample(g, approximate); })
                    return law.sample(g, approximate);
                else if constexpr (requires { sample(law, g, approximate); })
                    return sample(law, g, approximate);
                else
                    return native_sample_fn{}(law, g);
            }
        };

        // densité dP/dν : pdf (Lebesgue) ou pmf (comptage), ou le membre density de la loi ; avec
        // les étiquettes de mode.
        struct density_fn
        {
            template <class L, class... M>
                requires mode_set<M...>
                         && (requires(L const& law, typename L::value_type const& x) { law.density(x, M{}...); }
                             || requires(L const& law, typename L::value_type const& x) { pdf_fn{}(law, x, M{}...); }
                             || requires(L const& law, typename L::value_type const& x) { pmf_fn{}(law, x, M{}...); })
            constexpr auto operator()(L const& law, typename L::value_type const& x, M... m) const
            {
                if constexpr (requires { law.density(x, m...); })
                    return law.density(x, m...);
                else if constexpr (requires { pdf_fn{}(law, x, m...); })
                    return pdf_fn{}(law, x, m...);
                else
                    return pmf_fn{}(law, x, m...);
            }
        };
        struct log_density_fn
        {
            template <class L, class... M>
                requires mode_set<M...>
                         && (requires(L const& law, typename L::value_type const& x) { law.log_density(x, M{}...); }
                             || requires(L const& law, typename L::value_type const& x) { log_pdf_fn{}(law, x, M{}...); }
                             || requires(L const& law, typename L::value_type const& x) { log_pmf_fn{}(law, x, M{}...); })
            constexpr auto operator()(L const& law, typename L::value_type const& x, M... m) const
            {
                if constexpr (requires { law.log_density(x, m...); })
                    return law.log_density(x, m...);
                else if constexpr (requires { log_pdf_fn{}(law, x, m...); })
                    return log_pdf_fn{}(law, x, m...);
                else
                    return log_pmf_fn{}(law, x, m...);
            }
        };
    }

    // Objets-fonctions : X.pdf(x), wsl::probability::mean(X)… (espace inline :
    // pas de conflit avec les fonctions amies des lois).
    inline namespace operations
    {
        inline constexpr detail::cpo::pdf_fn pdf{};
        inline constexpr detail::cpo::log_pdf_fn log_pdf{};
        inline constexpr detail::cpo::pmf_fn pmf{};
        inline constexpr detail::cpo::log_pmf_fn log_pmf{};
        inline constexpr detail::cpo::density_fn density{};
        inline constexpr detail::cpo::log_density_fn log_density{};
        inline constexpr detail::cpo::cdf_fn cdf{};
        inline constexpr detail::cpo::ccdf_fn ccdf{};
        inline constexpr detail::cpo::quantile_fn quantile{};
        inline constexpr detail::cpo::cquantile_fn cquantile{};
        inline constexpr detail::cpo::sample_fn sample{};
        inline constexpr detail::cpo::mean_fn mean{};
        inline constexpr detail::cpo::variance_fn variance{};
        inline constexpr detail::cpo::skewness_fn skewness{};
        inline constexpr detail::cpo::excess_kurtosis_fn excess_kurtosis{};
        inline constexpr detail::cpo::entropy_fn entropy{};
        inline constexpr detail::cpo::median_fn median{};
        inline constexpr detail::cpo::mode_fn mode{};
        inline constexpr detail::cpo::support_fn support{};
    }

    // Support, quand un intervalle (ou un pavé) a un sens : lois numériques et
    // vectorielles ; les objets combinatoires (permutations, graphes…) n'en ont pas.
    template <class L>
    concept has_support = probability_law<L> && requires(L const& law) {
        { wsl::probability::support(law) } -> std::same_as<interval<typename L::value_type>>;
    };

    // Lois à valeurs réelles.
    template <class L>
    concept real_law = has_support<L> && std::floating_point<typename L::value_type>;

    // Familles fermées par image affine (identité toujours vraie) ou par changement d'échelle
    // positif (vraie sous condition) : le membre X.pushforward(meas::affine_map) (décision 56).
    template <class L>
    concept affine_closed = real_law<L> && requires(L const& X, measure_theory::affine_map f) {
        { X.pushforward(f) } -> std::same_as<L>;
    };
    template <class L>
    concept scale_closed = real_law<L> && measure_theory::detail::conditionally_pushforward_closed<L, measure_theory::affine_map>;

    // Constantes et opérations : la capacité, testée en approché (quel que soit le défaut du projet).
    template <class L> concept has_mean = requires(L const& law) { wsl::probability::mean(law, approximate); };
    template <class L> concept has_variance = requires(L const& law) { wsl::probability::variance(law, approximate); };
    template <class L> concept has_skewness = requires(L const& law) { wsl::probability::skewness(law, approximate); };
    template <class L> concept has_excess_kurtosis = requires(L const& law) { wsl::probability::excess_kurtosis(law, approximate); };
    template <class L> concept has_entropy = requires(L const& law) { wsl::probability::entropy(law, approximate); };
    template <class L> concept has_median = requires(L const& law) { wsl::probability::median(law, approximate); };
    template <class L> concept has_mode = requires(L const& law) { wsl::probability::mode(law, approximate); };

    // Opérations.
    template <class L> concept has_pdf = requires(L const& law, typename L::value_type x) { wsl::probability::pdf(law, x, approximate); };
    template <class L> concept has_pmf = requires(L const& law, typename L::value_type x) { wsl::probability::pmf(law, x, approximate); };
    template <class L> concept has_density = requires(L const& law, typename L::value_type x) { wsl::probability::density(law, x, approximate); };
    template <class L> concept has_cdf = requires(L const& law, typename L::value_type x) { wsl::probability::cdf(law, x, approximate); };
    template <class L> concept has_ccdf = requires(L const& law, typename L::value_type x) { wsl::probability::ccdf(law, x, approximate); };
    template <class L> concept has_quantile = requires(L const& law) { wsl::probability::quantile(law, 0.5, approximate); };
    template <class L> concept has_cquantile = requires(L const& law) { wsl::probability::cquantile(law, 0.5, approximate); };

    template <class L, class G>
    concept samplable = std::uniform_random_bit_generator<G> && requires(L const& law, G& g) { wsl::probability::sample(law, g, approximate); };

    // Mesure de référence : meas::reference_measure(X), meas::reference_measure_t<L>
    // (design/interfaces.md, décision 55) ; déduite par law_interface, sinon déclarée par la loi.

    // Domaine des probabilités (décision 56) : les lois le déclarent (law_interface), et les
    // constructions de measure_theory dont toutes les composantes sont des lois en héritent
    // l'extension (membres d'une loi : <wsl/probability/constructions>).
    struct domain
    {
        template <class Self>
        struct extension;
    };

    // -----------------------------------------------------------------------
    // Base commune des lois (paramètre this explicite) : X(g, étiquettes…), X(n, g, étiquettes…) et X.density(x), X.log_density(x), à partir de X.sample(g) et de
    // X.pdf / X.pmf. X(n, g) rend exactement les n valeurs, et consomme exactement les
    // mots du moteur, de n appels X(g) successifs.
    // -----------------------------------------------------------------------
    struct law_interface
    {
        template <class Self, std::uniform_random_bit_generator G, class... M>
            requires mode_set<M...>
        constexpr auto operator()(this Self const& self, G& g, M... m)
        {
            return wsl::probability::sample(self, g, m...);
        }
        template <class Self, std::uniform_random_bit_generator G, class... M>
            requires mode_set<M...>
        constexpr auto operator()(this Self const& self, std::size_t n, G& g, M... m)
        {
            std::vector<std::remove_cvref_t<decltype(wsl::probability::sample(self, g, m...))>> out;
            out.reserve(n);
            for (std::size_t i = 0; i < n; ++i)
                out.push_back(wsl::probability::sample(self, g, m...));
            return out;
        }
        template <class Self, class X, class... M>
            requires mode_set<M...> && (requires(Self const& self, X const& x) { self.pdf(x, M{}...); } || requires(Self const& self, X const& x) { self.pmf(x, M{}...); })
        constexpr auto density(this Self const& self, X const& x, M... m)
        {
            if constexpr (requires { self.pdf(x, m...); })
                return self.pdf(x, m...);
            else
                return self.pmf(x, m...);
        }
        template <class Self, class X, class... M>
            requires mode_set<M...> && (requires(Self const& self, X const& x) { self.log_pdf(x, M{}...); } || requires(Self const& self, X const& x) { self.log_pmf(x, M{}...); })
        constexpr auto log_density(this Self const& self, X const& x, M... m)
        {
            if constexpr (requires { self.log_pdf(x, m...); })
                return self.log_pdf(x, m...);
            else
                return self.log_pmf(x, m...);
        }
        // Mesure de référence déduite (décision 55) : pmf → comptage sur value_type, quel qu'il
        // soit ; pdf sur un réel → Lebesgue sur ce réel. Sinon (densité sur ℝⁿ, la sphère, le
        // simplexe, des matrices…), la loi déclare la sienne : une densité n'a de sens que par
        // rapport à une mesure dite.
        template <class Self>
            requires requires(Self const& self, typename Self::value_type const& x) { self.pmf(x, approximate); }
                     || (std::is_floating_point_v<typename Self::value_type>
                         && requires(Self const& self, typename Self::value_type const& x) { self.pdf(x, approximate); })
        constexpr auto reference_measure(this Self const&) noexcept
        {
            using V = typename Self::value_type;
            if constexpr (requires(Self const& self, V const& x) { self.pmf(x, approximate); })
                return measure_theory::counting_measure<V>{};
            else
                return measure_theory::lebesgue_measure<V>{};
        }
        // Domaine des probabilités (décision 56).
        friend constexpr domain measure_domain(law_interface const&) noexcept { return {}; }
        // Une loi de probabilité est de masse 1.
        static constexpr double total_mass() noexcept { return 1; }
        friend constexpr bool operator==(law_interface const&, law_interface const&) noexcept = default;
    };

    // -----------------------------------------------------------------------
    // Adaptateur : une loi scalaire vue comme une distribution de <random>
    // (exigence RandomNumberDistribution, sans les flux << et >>).
    // -----------------------------------------------------------------------
    template <probability_law L>
        requires std::is_arithmetic_v<typename L::value_type> && has_support<L>
    class distribution
    {
    public:
        using result_type = typename L::value_type;

        struct param_type
        {
            using distribution_type = distribution;
            L law;
            friend constexpr bool operator==(param_type const&, param_type const&) = default;
        };

        constexpr explicit distribution(L law) : param_{law} {}
        constexpr explicit distribution(param_type const& p) : param_(p) {}

        constexpr void reset() noexcept {}

        template <std::uniform_random_bit_generator G>
        constexpr result_type operator()(G& g) const
        {
            return sample(param_.law, g);
        }

        template <std::uniform_random_bit_generator G>
        constexpr result_type operator()(G& g, param_type const& p) const
        {
            return sample(p.law, g);
        }

        constexpr param_type param() const { return param_; }
        constexpr void param(param_type const& p) { param_ = p; }
        constexpr L const& law() const noexcept { return param_.law; }

        constexpr result_type min() const { return param_.law.support().lower; }
        constexpr result_type max() const { return param_.law.support().upper; }

        friend constexpr bool operator==(distribution const&, distribution const&) = default;

    private:
        param_type param_;
    };

    template <probability_law L>
        requires std::is_arithmetic_v<typename L::value_type> && has_support<L>
    constexpr distribution<L> as_distribution(L law)
    {
        return distribution<L>(law);
    }
}

// Les constructions de measure_theory vues par les probabilités : règles et extension du domaine.
#include <wsl/probability/constructions.hpp>
