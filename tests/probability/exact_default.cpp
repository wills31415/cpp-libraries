// WSL_EXACT, mode strict pour les lois (design/interfaces.md, décisions 50, 52 et 57) : le défaut est
// exact ; une opération sans version exacte ne compile qu'avec wsl::approximate écrit en clair, et
// la bibliothèque l'écrit elle-même dans ses appels internes. Ce test instancie toutes les
// opérations de nombreuses lois et constructions, en approché, sous WSL_EXACT.
#define WSL_EXACT 1
#include <wsl/measure_theory.hpp>
#include <wsl/probability.hpp>
#include <wsl/random.hpp>

#include <cassert>
#include <cmath>
#include <cstdio>
#include <type_traits>

namespace meas = wsl::measure_theory;
namespace proba = wsl::probability;
namespace laws = wsl::probability::laws;

namespace
{
    template <class L>
    concept cdf_by_default = requires(L const& X, typename L::value_type x) { X.cdf(x); };
    template <class L>
    concept mean_by_default = requires(L const& X) { X.mean(); };
    template <class L>
    concept exact_support = requires(L const& X) { X.support(wsl::exact); };

    int count = 0;

    // Toutes les opérations que la loi a, en approché.
    template <class L>
    void exercise(L const& X, typename L::value_type const& x)
    {
        auto const a = wsl::approximate;
        wsl::random::engines::xoshiro256pp g(1);
        if constexpr (requires { X.pdf(x, a); }) (void)X.pdf(x, a);
        if constexpr (requires { X.log_pdf(x, a); }) (void)X.log_pdf(x, a);
        if constexpr (requires { X.pmf(x, a); }) (void)X.pmf(x, a);
        if constexpr (requires { X.log_pmf(x, a); }) (void)X.log_pmf(x, a);
        if constexpr (requires { X.cdf(x, a); }) (void)X.cdf(x, a);
        if constexpr (requires { X.ccdf(x, a); }) (void)X.ccdf(x, a);
        if constexpr (requires { X.quantile(0.3, a); }) (void)X.quantile(0.3, a);
        if constexpr (requires { X.cquantile(0.3, a); }) (void)X.cquantile(0.3, a);
        if constexpr (requires { X.mean(a); }) (void)X.mean(a);
        if constexpr (requires { X.variance(a); }) (void)X.variance(a);
        if constexpr (requires { X.skewness(a); }) (void)X.skewness(a);
        if constexpr (requires { X.excess_kurtosis(a); }) (void)X.excess_kurtosis(a);
        if constexpr (requires { X.entropy(a); }) (void)X.entropy(a);
        if constexpr (requires { X.median(a); }) (void)X.median(a);
        if constexpr (requires { X.mode(a); }) (void)X.mode(a);
        if constexpr (requires { meas::density(X, x, a); }) (void)meas::density(X, x, a);
        if constexpr (requires { proba::cdf(X, x, a); }) (void)proba::cdf(X, x, a);
        (void)proba::sample(X, g, a);
        (void)X(g, a);
        ++count;
    }
}

int main()
{
    // Refus par défaut, acceptation en clair (décision 57).
    static_assert(!cdf_by_default<laws::normal<>> && !mean_by_default<laws::lognormal<>> && exact_support<laws::normal<>>);
    static_assert(mean_by_default<laws::gamma<>> && mean_by_default<laws::binomial<>>);   // moments rationnels : exacts
    static_assert(proba::has_cdf<laws::normal<>> && proba::has_mean<laws::gamma<>>);   // la capacité, en approché

    wsl::random::engines::xoshiro256pp e(2);
    laws::normal const N({.mean = 1.0, .stddev = 2.0});
    laws::gamma const G({.rate = 2.0, .shape = 3.0});
    laws::poisson const P({.mean = 3.0});
    laws::binomial const B({.trials = 10, .p = 0.3});
    laws::student_t const T({.degrees_of_freedom = 4.0});
    exercise(N, 0.5);
    exercise(G, 0.5);
    exercise(P, std::int64_t(2));
    exercise(B, std::int64_t(2));
    exercise(T, 0.5);
    exercise(laws::uniform({.lower = 2.0, .upper = 6.0}), 3.0);
    exercise(laws::discrete_uniform({.lower = 1, .upper = 6}), std::int64_t(3));
    exercise(laws::exponential({.rate = 1.0}), 0.5);
    exercise(laws::geometric({.p = 0.5}), std::int64_t(1));
    exercise(laws::cauchy({.location = 2.0, .scale = 3.0}), 0.5);
    exercise(laws::laplace({.location = 1.0, .scale = 2.0}), 0.5);
    exercise(laws::logistic({.location = 3.0, .scale = 1.0}), 0.5);
    exercise(laws::beta({.alpha = 2.0, .beta = 3.0}), 0.3);
    exercise(laws::fisher_f({.d1 = 3, .d2 = 7}), 0.5);
    exercise(laws::weibull({.scale = 2.0, .shape = 1.5}), 0.5);
    exercise(laws::pareto({.scale = 2.0, .shape = 2.5}), 3.0);
    exercise(laws::gumbel({.location = 0.0, .scale = 1.0}), 0.5);
    exercise(laws::frechet({.location = 1.0, .scale = 2.0, .shape = 3.0}), 2.5);
    exercise(laws::negative_binomial({.successes = 3.0, .p = 0.4}), std::int64_t(2));
    exercise(laws::beta_binomial({.trials = 8, .alpha = 2.0, .beta = 3.0}), std::int64_t(2));
    exercise(laws::logarithmic({.p = 0.3}), std::int64_t(2));
    exercise(laws::discrete_gaussian({.location = 1.5, .scale = 2.0}), std::int64_t(1));
    exercise(laws::hypergeometric({.population = 50, .successes = 20, .draws = 10}), std::int64_t(4));
    exercise(laws::categorical({.p = {0.2, 0.5, 0.3}}), std::size_t(1));
    exercise(laws::erlang({.rate = 1.5, .shape = 3}), 0.5);
    exercise(laws::chi_squared({.degrees_of_freedom = 3.0}), 0.5);
    exercise(laws::lognormal({.log_mean = 0.0, .log_stddev = 0.5}), 0.5);
    exercise(laws::rayleigh({.scale = 2.0}), 0.5);
    exercise(laws::triangular({.lower = 0.0, .mode = 1.0, .upper = 3.0}), 0.5);
    exercise(laws::arcsine({.lower = -1.0, .upper = 1.0}), 0.5);
    exercise(laws::inverse_gaussian({.mean = 2.0, .shape = 3.0}), 0.5);
    exercise(laws::skew_normal({.location = 1.0, .scale = 2.0, .shape = -3.0}), 0.5);
    exercise(laws::stable({.location = 1.0, .scale = 2.0, .alpha = 1.5, .beta = 0.5}), 0.5);
    exercise(laws::von_mises({.location = 0.5, .concentration = 4.0}), 0.5);
    exercise(laws::rice({.scale = 1.0, .noncentrality = 1.0}), 0.5);
    exercise(laws::skellam({.mean1 = 0.4, .mean2 = 6.0}), std::int64_t(-2));
    exercise(laws::zipf({.size = 10, .exponent = 1.0}), std::int64_t(3));
    exercise(laws::bernoulli({.p = 0.3}), true);
    // Multivariées, combinatoires, matrices.
    exercise(laws::multivariate_normal<double, 2>({.mean = {1.0, 2.0}, .covariance = {{1.0, 0.5}, {0.5, 2.0}}}), {0.5, 1.5});
    exercise(laws::dirichlet<double, 3>({.alpha = {1.0, 2.0, 3.0}}), {0.2, 0.3, 0.5});
    exercise(laws::uniform_sphere<double, 3>(), {1.0, 0.0, 0.0});
    exercise(laws::uniform_ball<double, 3>(), {0.1, 0.2, 0.3});
    laws::uniform_subset const S({.size = 10});
    exercise(S, S(e, wsl::approximate));
    exercise(laws::uniform_orthogonal_group<double, 3>(), proba::square_matrix<double, 3>{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}});
    exercise(laws::dirac<>({.point = 2.0}), 2.0);
    auto const drawn = [&e](auto const& X) { exercise(X, X(e, wsl::approximate)); };
    drawn(laws::multivariate_student_t<double, 2>({.location = {0, 1}, .scale = {{1, 0.3}, {0.3, 2}}, .degrees_of_freedom = 4}));
    drawn(laws::multinomial<std::int64_t, 3>({.trials = 10, .p = {0.2, 0.3, 0.5}}));
    drawn(laws::wishart<double, 2>({.scale = {{1, 0.2}, {0.2, 2}}, .degrees_of_freedom = 5}));
    drawn(laws::inverse_wishart<double, 2>({.scale = {{1, 0.2}, {0.2, 2}}, .degrees_of_freedom = 6}));
    drawn(laws::goe<double, 3>());
    drawn(laws::gue<double, 3>());
    drawn(laws::uniform_unitary_group<double, 2>());
    drawn(laws::ewens({.size = 10, .theta = 2.0}));
    drawn(laws::mallows({.size = 10, .q = 0.5}));
    drawn(laws::bernoulli_subset({.size = 10, .p = 0.3}));
    drawn(laws::uniform_combination({.size = 10, .count = 3}));
    drawn(laws::uniform_word({.length = 5, .alphabet = 4}));
    drawn(laws::uniform_set_partition({.size = 6}));
    drawn(laws::uniform_composition({.total = 10, .parts = 3}));
    drawn(laws::uniform_integer_partition({.total = 10}));
    drawn(wsl::probability::stochastic_processes::processes::dirichlet_multinomial({.trials = 10, .alpha = {1.0, 2.0}}));
    drawn(wsl::probability::stochastic_processes::processes::ewens_partition({.size = 10, .theta = 1.5}));
    drawn(laws::erdos_renyi({.vertices = 10, .p = 0.3}));
    drawn(laws::uniform_graph({.vertices = 10, .edges = 12}));
    drawn(laws::barabasi_albert({.vertices = 10, .edges = 2}));
    drawn(laws::random_regular_graph({.vertices = 10, .degree = 3}));
    drawn(laws::uniform_tree({.vertices = 10}));
    drawn(laws::uniform_binary_tree({.vertices = 10}));
    // Constructions et lois composées.
    exercise(meas::product(N, G), {0.5, 1.0});
    exercise(meas::tensor_power<3>(N), {0.5, 1.0, 2.0});
    exercise(meas::pushforward(T, meas::affine({.scale = -2, .shift = 5})), 1.0);
    exercise(meas::pushforward(G, meas::affine({.scale = 3})), 1.0);
    exercise(meas::convolution(P, B), std::int64_t(4));
    exercise(meas::convolution(laws::exponential({.rate = 2.0}), G), 1.0);
    exercise(proba::mixture(meas::weighted(0.3, N), meas::weighted(0.7, G)), 0.5);
    exercise(proba::mixture(meas::weighted(0.3, laws::dirac<>({.point = 0.0})), meas::weighted(0.7, G)), 0.5);
    exercise(proba::truncate(N, {.lower = 0.0, .upper = 3.0}), 1.0);
    // Variables aléatoires : loi d'une expression.
    proba::variable const X{laws::normal<>()};
    proba::variable const Y{laws::exponential<>()};
    exercise(proba::law(2 * X + 1), 0.5);
    exercise(proba::law(X + Y), 0.5);
    // Exactes, acceptées par défaut : supports, Dirac.
    laws::dirac<> const D({.point = 2.0});
    assert(N.support().lower == -INFINITY && D.mean() == 2 && D.cdf(2.0) == 1 && D.quantile(0.5, wsl::exact) == 2);
    // Moments rationnels exacts, par défaut : un seul arrondi de la valeur exacte.
    assert(G.mean() == 1.5 && G.variance() == 0.75 && laws::exponential({.rate = 3.0}).mean() == 1.0 / 3);
    assert(laws::binomial({.trials = 10, .p = 0.1}).variance() == 0.9 && laws::uniform({.lower = 0.0, .upper = 1.0}).variance() == 1.0 / 12);
    assert(laws::geometric({.p = 0.25}).variance() == 12 && laws::binomial({.trials = 9, .p = 0.5}).mode() == 5);
    // Composées structurelles (décision 57) : exactes si les composantes le sont ; calculées : refusées.
    auto const J = meas::product(N, G);
    static_assert(mean_by_default<decltype(J)> && !mean_by_default<decltype(meas::product(N, laws::lognormal({.log_mean = 0.0, .log_stddev = 0.5})))> && !cdf_by_default<decltype(J)>);
    assert(J.mean()[0] == 1.0 && J.mean()[1] == 1.5 && meas::tensor_power<2>(G).variance()[1] == 0.75 && J.support(wsl::exact).lower[1] == 0);
    std::printf("probability.exact_default : OK (%d lois)\n", count);
}
