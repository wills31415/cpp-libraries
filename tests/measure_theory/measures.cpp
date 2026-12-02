// Mesures (design/interfaces.md, décisions 53 à 55) : concept, mesures de référence,
// puissance tensorielle, références des lois.
#include <wsl/measure_theory.hpp>
#include <wsl/probability.hpp>
#include <wsl/random.hpp>

#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <type_traits>
#include <vector>

namespace meas = wsl::measure_theory;
namespace proba = wsl::probability;
namespace laws = wsl::probability::laws;

namespace
{
    bool same(double a, double b) { return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b); }

    // Mesures de référence : objets, leur propre référence, dimension dans le type ou l'objet.
    static_assert(meas::measure<meas::lebesgue_measure<float>> && meas::measure<meas::counting_measure<int>>);
    static_assert(meas::reference_measure(meas::lebesgue) == meas::lebesgue && meas::total_mass(meas::lebesgue) == std::numeric_limits<double>::infinity());
    static_assert(std::is_same_v<decltype(meas::dirac(2.5)), meas::dirac_measure<double>>);
    static_assert(meas::density(meas::dirac(2.5), 2.5) == 1 && meas::density(meas::dirac(2.5), 2.0) == 0 && meas::total_mass(meas::dirac(1)) == 1);
    static_assert(meas::reference_measure(meas::dirac(3)) == meas::dirac(3));   // sa propre référence (décision 56)
    static_assert(meas::sphere_surface<3>().dimension() == 3 && meas::sphere_surface(5).dimension() == 5 && meas::simplex(4) == meas::simplex(4) && !(meas::simplex(4) == meas::simplex(3)));
    static_assert(std::is_same_v<meas::sphere_surface_measure<double, 3>::value_type, std::array<double, 3>> && std::is_same_v<decltype(meas::sphere_surface<float>(2))::value_type, std::vector<float>>);
    static_assert(std::is_empty_v<meas::simplex_measure<double, 3>> && std::is_empty_v<meas::lebesgue_measure<double>>);

    // λ³, λⁿ : points, référence, pas de tirage.
    constexpr auto L3 = meas::tensor_power<3>(meas::lebesgue);
    static_assert(std::is_same_v<decltype(L3)::value_type, std::array<double, 3>> && L3.dimension() == 3 && meas::reference_measure(L3) == L3);
    static_assert(meas::tensor_power(meas::lebesgue, 4).dimension() == 4 && meas::tensor_power(meas::lebesgue, 4) != meas::tensor_power(meas::lebesgue, 3));
    template <class M>
    concept callable = requires(M const& m, wsl::random::engines::xoshiro256pp g) { m(g); };
    template <class M>
    concept has_sampling = requires { M::sampling; };
    template <class M>
    concept has_cdf = requires(M const& m, typename M::value_type x) { m.cdf(x); };
    static_assert(!callable<decltype(L3)> && !has_sampling<decltype(L3)> && !callable<meas::tensor_power_measure<laws::normal<>, 3>>);
    static_assert(!proba::probability_law<decltype(L3)>);

    // Références des lois (décision 55) : déduites, ou déclarées par les lois multivariées continues.
    template <class L, class R>
    constexpr bool reference_is = std::is_same_v<meas::reference_measure_t<L>, R> && meas::measure<L>;
    static_assert(reference_is<laws::normal<float>, meas::lebesgue_measure<float>> && reference_is<laws::poisson<>, meas::counting_measure<std::int64_t>>);
    static_assert(reference_is<laws::multinomial<std::int64_t, 4>, meas::counting_measure<std::array<std::int64_t, 4>>>);
    static_assert(reference_is<laws::multivariate_normal<double, 3>, meas::tensor_power_measure<meas::lebesgue_measure<double>, 3>>);
    static_assert(reference_is<laws::multivariate_student_t<float>, meas::tensor_power_measure<meas::lebesgue_measure<float>>>);
    static_assert(reference_is<laws::uniform_ball<double, 4>, meas::tensor_power_measure<meas::lebesgue_measure<double>, 4>>);
    static_assert(reference_is<laws::uniform_sphere<double, 3>, meas::sphere_surface_measure<double, 3>>);
    static_assert(reference_is<laws::dirichlet<double, 3>, meas::simplex_measure<double, 3>>);
    static_assert(reference_is<laws::wishart<double, 2>, meas::symmetric_matrices_measure<proba::square_matrix<double, 2>, 2>>);
    static_assert(reference_is<laws::inverse_wishart<>, meas::symmetric_matrices_measure<proba::square_matrix<double>>>);
    static_assert(reference_is<laws::goe<double, 3>, meas::symmetric_matrices_measure<proba::square_matrix<double, 3>, 3>>);
    static_assert(reference_is<laws::gue<double, 3>, meas::hermitian_matrices_measure<proba::square_matrix<std::complex<double>, 3>, 3>>);

    void references_at_run_time()
    {
        laws::multivariate_normal<> const M({.mean = {0.0, 1.0, 2.0}, .covariance = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}});
        assert(meas::reference_measure(M) == meas::tensor_power(meas::lebesgue, 3) && meas::reference_measure(M) != meas::tensor_power(meas::lebesgue, 2));
        assert(meas::reference_measure(laws::uniform_sphere<>({.dimension = 4})) == meas::sphere_surface(4));
        assert(meas::reference_measure(laws::dirichlet<>({.alpha = {1.0, 2.0}})) == meas::simplex(2));
    }

    // N^⊗3 : capacités propagées, reconnue par wsl::probability.
    void tensor_power_of_laws()
    {
        laws::normal const N({.mean = 1.0, .stddev = 2.0});
        auto const X = meas::tensor_power<3>(N);
        using X_t = std::remove_const_t<decltype(X)>;
        static_assert(proba::probability_law<X_t> && X_t::sampling == laws::normal<>::sampling && meas::has_density<X_t>);
        static_assert(meas::reference_measure(meas::tensor_power<3>(laws::normal<>{})) == L3);

        // Tirage : trois tirages natifs, dans l'ordre ; exact si celui de N l'est.
        wsl::random::engines::xoshiro256pp g(53), h(53);
        auto const x = X.sample(g);
        for (double v : x)
            assert(same(v, N.sample(h)));
        auto const y = proba::detail::sample(X, g, wsl::exact);
        for (double v : y)
            assert(same(v, wsl::probability::detail::sample(N, h, wsl::exact)));
        auto const z = proba::detail::sample(X, g);
        for (double v : z)
            assert(same(v, wsl::probability::detail::sample(N, h)));
        assert(proba::detail::sample(X, g).size() == 3);

        // Densité : produit arrondi une fois ; log-densité : somme ; les objets-fonctions de proba.
        std::array<double, 3> const p{0.5, -1.0, 3.0};
        double const naive = N.pdf(0.5) * N.pdf(-1.0) * N.pdf(3.0);
        assert(std::abs(meas::density(X, p) / naive - 1) < 1e-15 && same(proba::pdf(X, p), meas::density(X, p)));
        assert(std::abs(meas::log_density(X, p) - (N.log_pdf(0.5) + N.log_pdf(-1.0) + N.log_pdf(3.0))) < 1e-14);
        assert(std::abs(X.cdf(p) / (N.cdf(0.5) * N.cdf(-1.0) * N.cdf(3.0)) - 1) < 1e-15);
        assert(X.mean() == (std::array<double, 3>{1, 1, 1}) && X.variance()[2] == 4 && X.support().lower()[0] == -std::numeric_limits<double>::infinity());
        assert(same(X.entropy(), 3 * N.entropy()));
        // Produits intermédiaires hors des flottants (4·10¹⁵⁹ × 4·10¹⁵⁹ × 10⁻³⁰⁰), résultat normal :
        // un seul arrondi, à l'échelle.
        laws::normal const narrow({.mean = 0.0, .stddev = 1e-160});
        auto const W = meas::tensor_power<3>(narrow);
        std::array<double, 3> const q{0.0, 0.0, 4.6e-159};
        assert(narrow.pdf(0.0) * narrow.pdf(0.0) == std::numeric_limits<double>::infinity());
        assert(std::abs(W.density(q) / std::exp(W.log_density(q)) - 1) < 1e-11);
        // Mesure de Dirac : densité par rapport au comptage.
        auto const D = meas::tensor_power(meas::dirac(0.0), 2);
        assert(meas::density(D, {0.0, 0.0}) == 1 && meas::density(D, {0.0, 1.0}) == 0 && meas::density(D, {0.0}) == 0);
        assert(meas::log_density(D, {0.0}) == -std::numeric_limits<double>::infinity());

        // Dimension lue à l'exécution : un point d'une autre dimension est hors de l'espace.
        auto const Y = meas::tensor_power(N, 2);
        assert(Y.density({0.5, -1.0}) > 0 && Y.density({0.5}) == 0 && std::isnan(Y.cdf({0.5})));

        // Comptage : une loi discrète.
        auto const P = meas::tensor_power<2>(laws::poisson<>({.mean = 2.0}));
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(P)>, meas::tensor_power_measure<meas::counting_measure<std::int64_t>, 2>>);
        assert(std::abs(proba::pmf(P, {1, 2}) / (P.base().pmf(1) * P.base().pmf(2)) - 1) < 1e-15);
    }

    // Produit : points std::array (homogène) ou std::tuple ; référence ; capacités ; tirage.
    void products()
    {
        laws::normal const N({.mean = 0.0, .stddev = 1.0});
        laws::exponential const E({.rate = 2.0});
        laws::poisson const P({.mean = 3.0});
        auto const K = meas::product(N, E);
        auto const J = meas::product(N, P);
        static_assert(std::is_same_v<decltype(K)::value_type, std::array<double, 2>> && std::is_same_v<decltype(J)::value_type, std::tuple<double, std::int64_t>>);
        // λ ⊗ λ est λ², la référence d'une normale de dimension 2 ; λ ⊗ comptage reste un produit.
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(K)>, meas::reference_measure_t<laws::multivariate_normal<double, 2>>>);
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(J)>, meas::product_measure<meas::lebesgue_measure<double>, meas::counting_measure<std::int64_t>>>);
        static_assert(meas::measure<decltype(J)> && proba::probability_law<decltype(J)> && !proba::has_pdf<decltype(J)> && meas::has_density<decltype(J)>);
        static_assert(!callable<decltype(meas::product(meas::lebesgue, meas::counting_measure<int>{}))>);
        static_assert(decltype(K)::sampling == proba::exactness::exact && decltype(J)::sampling == laws::poisson<>::sampling);

        assert(std::abs(meas::density(J, {0.5, 2}) / (N.pdf(0.5) * P.pmf(2)) - 1) < 1e-15);
        assert(std::abs(meas::log_density(J, {0.5, 2}) - (N.log_pdf(0.5) + P.log_pmf(2))) < 1e-14);
        assert(std::abs(K.cdf({0.0, 1.0}) / (0.5 * E.cdf(1.0)) - 1) < 1e-15 && K.mean()[1] == 0.5 && std::get<1>(J.mean()) == 3);
        assert(K.pdf({0.5, -1.0}) == 0 && K.log_pdf({0.5, -1.0}) == -std::numeric_limits<double>::infinity());
        assert(std::abs(K.entropy() - (N.entropy() + E.entropy())) < 1e-15 && K.support().lower()[1] == 0);

        wsl::random::engines::xoshiro256pp g(39), h(39);
        auto const [x, k] = proba::detail::sample(J, g);
        assert(same(x, proba::detail::sample(N, h)) && k == proba::detail::sample(P, h));
        auto const [u, v] = proba::detail::sample(K, g, wsl::exact);
        assert(same(u, proba::detail::sample(N, h, wsl::exact)) && same(v, proba::detail::sample(E, h, wsl::exact)));
        assert(meas::product(N, E) == K && K.component<1>() == E && decltype(K)::size() == 2);
        // Domaine commun (décision 56) : N ⊗ λ n'est pas une loi ; théorie de la mesure seulement.
        auto const NL = meas::product(N, meas::lebesgue);
        static_assert(meas::has_density<decltype(NL)> && !has_cdf<decltype(NL)> && !callable<decltype(NL)> && !has_sampling<decltype(NL)>);
        assert(meas::density(NL, {0.5, 3.0}) == N.pdf(0.5));
    }

    // Image : références et capacités selon l'application déclarée.
    void pushforwards()
    {
        laws::normal const N({.mean = 1.0, .stddev = 2.0});
        laws::student_t const T({.degrees_of_freedom = 4.0});
        static_assert(std::is_same_v<decltype(meas::pushforward(N, meas::affine({.scale = 3}))), laws::normal<>>);   // famille fermée
        auto const Z = meas::pushforward(T, meas::affine({.scale = -2, .shift = 5}));
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(Z)>, meas::lebesgue_measure<double>> && meas::has_density<decltype(Z)>);
        assert(std::abs(meas::density(Z, 1.0) - T.pdf(2.0) / 2) < 1e-16 && Z.cdf(1.0) == T.ccdf(2.0));
        auto const L = meas::pushforward(N, meas::increasing([](double x) { return 2 * x; }, [](double y) { return y / 2; }, [](double) { return 0.5; }));
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(L)>, meas::lebesgue_measure<double>>);
        assert(L.cdf(2.0) == N.cdf(1.0) && L.density(2.0) == N.pdf(1.0) * 0.5);
        // Application quelconque : tirage seul, la mesure image est sa propre référence.
        auto const Q = meas::pushforward(N, [](double x) { return x * x; });
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(Q)>, meas::pushforward_measure<meas::lebesgue_measure<double>, std::remove_cvref_t<decltype(Q.map())>>>
                      && !meas::has_density<decltype(Q)>);   // f#λ
        static_assert(proba::probability_law<decltype(Q)> && decltype(Q)::sampling == proba::exactness::approximate);
        wsl::random::engines::xoshiro256pp g(21), h(21);
        double const x = N.sample(h);
        assert(same(Q.sample(g), x * x));
        // Image d'une mesure sans tirage : pas de tirage.
        static_assert(!callable<decltype(meas::pushforward(meas::lebesgue, meas::affine({.scale = 2})))>);
    }

    // Somme pondérée, normalisation, mélange = normalize ∘ weighted_sum.
    void weighted_sums()
    {
        laws::normal const N({.mean = 0.0, .stddev = 1.0});
        laws::gamma const G({.rate = 1.0, .shape = 3.0});
        auto const S = meas::weighted_sum(meas::weighted(2.0, N), meas::weighted(3.0, G));
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(S)>, meas::lebesgue_measure<double>> && !proba::probability_law<decltype(S)>);
        assert(meas::total_mass(S) == 5 && std::abs(meas::density(S, 0.5) / (2 * N.pdf(0.5) + 3 * G.pdf(0.5)) - 1) < 1e-15);
        static_assert(!has_cdf<decltype(S)> && !callable<decltype(S)>);   // pas une loi : ni répartition ni tirage
        // Références différentes : la somme est sa propre référence, sans densité.
        auto const D = meas::weighted_sum(meas::weighted(1.0, meas::lebesgue), meas::weighted(1.0, meas::counting_measure<double>{}));
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(D)>, meas::weighted_sum_measure<meas::lebesgue_measure<double>, meas::counting_measure<double>>>
                      && !meas::has_density<decltype(D)>);   // Σ νᵢ
        // Normalisation d'une mesure finie quelconque : δ₁ et δ₂, références distinctes (avec état) :
        // Σ δ, sans densité ; la gamma gonflée en zéro aura λ + δ₀ (décision 56).
        auto const P = proba::normalize(meas::weighted_sum(meas::weighted(1.0, meas::dirac(1.0)), meas::weighted(3.0, meas::dirac(2.0))));
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(P)>, meas::weighted_sum_measure<meas::dirac_measure<double>, meas::dirac_measure<double>>>);
        assert(meas::total_mass(P) == 1 && meas::total_mass(P.base()) == 4 && !meas::has_density<decltype(P)>);
        auto const Z = meas::weighted_sum(meas::weighted(0.5, meas::lebesgue), meas::weighted(0.5, meas::dirac(0.0)));
        assert(meas::reference_measure(Z).component<1>() == meas::dirac(0.0) && meas::reference_measure(Z).weight(1) == 1);
        // Mélange : le même type que normalize(weighted_sum(…)).
        auto const M = proba::mixture(meas::weighted(2.0, N), meas::weighted(3.0, G));
        static_assert(std::is_same_v<std::remove_const_t<decltype(M)>, decltype(proba::normalize(S))> && proba::probability_law<std::remove_const_t<decltype(M)>>);
        assert(std::abs(M.pdf(0.5) / (meas::density(S, 0.5) / 5) - 1) < 1e-15 && M.base() == S);
    }

    // Convolution : identités, références, densité, tirage.
    void convolutions()
    {
        static_assert(std::is_same_v<decltype(meas::convolution(laws::normal<>{}, laws::normal<>{})), laws::normal<>>);
        auto const PB = meas::convolution(laws::poisson({.mean = 2.0}), laws::binomial({.trials = 10, .p = 0.3}));
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(PB)>, meas::counting_measure<std::int64_t>> && meas::has_density<decltype(PB)>);
        assert(meas::density(PB, 4) == PB.pmf(4) && PB.pmf(4) > 0);
        auto const ST = meas::convolution(laws::student_t({.degrees_of_freedom = 3.0}), laws::uniform({.lower = 0.0, .upper = 1.0}));
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(ST)>, meas::lebesgue_measure<double>> && !meas::has_density<decltype(ST)>);
        wsl::random::engines::xoshiro256pp g(5), h(5);
        auto const k = proba::detail::sample(PB, g);
        assert(k == proba::detail::sample(laws::poisson({.mean = 2.0}), h) + proba::detail::sample(laws::binomial({.trials = 10, .p = 0.3}), h));
    }

    // Contextes (décision 56) : la mesure de Dirac et la loi de Dirac, une seule définition ;
    // lois uniformes sur O(n), U(n) : mesures de Haar normalisées lues comme des lois.
    void contexts()
    {
        auto const m = meas::dirac(2.0);
        laws::dirac<> const D({.point = 2.0});
        static_assert(std::is_same_v<std::remove_const_t<decltype(D)>, meas::dirac_measure<double, proba::domain>>);
        static_assert(proba::probability_law<laws::dirac<>> && !proba::probability_law<meas::dirac_measure<double>> && !callable<decltype(m)>);
        assert(m == D && D == m && meas::reference_measure(D) == m && meas::dirac_measure<double>(D) == D);
        wsl::random::engines::xoshiro256pp g(3), h(3);
        assert(proba::detail::sample(D, g) == 2.0 && proba::detail::sample(D, g, wsl::exact) == 2.0 && g == h);                 // aucun mot consommé
        assert(D.pmf(2.0) == 1 && D.pmf(1.0) == 0 && D.cdf(1.9) == 0 && D.cdf(2.0) == 1 && D.ccdf(2.0) == 0);
        assert(D.quantile(0.3) == 2.0 && D.mean() == 2.0 && D.variance() == 0 && D.support().lower() == 2.0 && proba::has_support<laws::dirac<>>);
        // Loi gonflée en zéro : 0,3 δ₀ + 0,7 Γ ; référence δ₀ + λ (décision 56).
        laws::gamma const G({.rate = 1.0, .shape = 2.0});
        auto const Z = proba::mixture(meas::weighted(0.3, laws::dirac<>({.point = 0.0})), meas::weighted(0.7, G));
        static_assert(std::is_same_v<meas::reference_measure_t<decltype(Z)>, meas::weighted_sum_measure<meas::dirac_measure<double>, meas::lebesgue_measure<double>>>);
        assert(std::abs(Z.cdf(0.0) - 0.3) < 1e-16 && std::abs(Z.cdf(1.0) - (0.3 + 0.7 * G.cdf(1.0))) < 1e-15);
        int zeros = 0;
        for (int i = 0; i < 10000; ++i)
            zeros += proba::detail::sample(Z, g) == 0.0;
        assert(zeros > 2800 && zeros < 3200);
        // Lois uniformes sur les groupes compacts : densité 1 par rapport à la mesure de Haar normalisée.
        laws::uniform_orthogonal_group<double, 3> const O;
        using O_t = std::remove_const_t<decltype(O)>;
        static_assert(std::is_same_v<meas::reference_measure_t<O_t>, meas::orthogonal_group_haar_measure<proba::square_matrix<double, 3>, 3>>);
        static_assert(proba::probability_law<O_t> && meas::measure<O_t> && O_t::sampling == proba::exactness::approximate);
        auto const Q = proba::detail::sample(O, g);
        assert(meas::density(O, Q) == 1 && meas::total_mass(O) == 1 && O.dimension() == 3);
        laws::uniform_unitary_group<> const U({.dimension = 2});
        assert(proba::detail::sample(U, g).extent(0) == 2 && meas::reference_measure(U).dimension() == 2);
        auto const J = meas::product(O, laws::normal<>{});                      // un produit de lois : une loi
        static_assert(proba::probability_law<decltype(J)>);
    }
}

int main()
{
    references_at_run_time();
    tensor_power_of_laws();
    products();
    pushforwards();
    weighted_sums();
    convolutions();
    contexts();
    std::puts("measure_theory.measures : OK");
}
