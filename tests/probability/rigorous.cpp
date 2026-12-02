// Lois sur les nombres rigoureux (design/interfaces.md, décisions 67, 68 et 77 ; #109) : premier
// argument RealType = wsl::rational ou wsl::real ; formules exactes, résultat par clôture
// (rationnel tant que tout reste dans ℚ, réel sinon), domaines (std::domain_error), quantiles
// entiers décidés dans ℚ, et les mêmes valeurs que les lois en double, à l'arrondi près.
#include <wsl/numbers.hpp>
#include <wsl/probability.hpp>
#include <wsl/random.hpp>

#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <type_traits>

namespace laws = wsl::probability::laws;
using wsl::rational;
using wsl::real;
using Q = rational;

namespace
{
    template <class E, class Fn>
    bool throws(Fn f)
    {
        try { (void)f(); } catch (E const&) { return true; }
        return false;
    }
    bool near(double a, double b) { return std::fabs(a - b) <= 2e-15 * std::fabs(b) + 1e-300; }   // p = 1/3 contre son double
}

int main()
{
    // Uniforme : cdf rationnelle d'un rationnel, réelle d'un réel ; entropie réelle.
    laws::uniform<Q> const U({.lower = 0, .upper = 3});
    static_assert(std::is_same_v<decltype(U.cdf(Q(1))), Q> && std::is_same_v<decltype(U.cdf(real(1))), real>);
    assert(U.cdf(Q(1)) == Q(1, 3) && U.cdf(5) == 1 && U.pdf(Q(1)) == Q(1, 3) && U.pdf(-1) == 0);
    assert(U.mean() == Q(3, 2) && U.variance() == Q(3, 4) && U.quantile(Q(1, 3)) == 1);
    assert(near(double(U.entropy()), std::log(3.0)) && double(U.support().upper()) == 3);
    assert(throws<std::domain_error>([&] { return U.quantile(0); }) && throws<std::domain_error>([&] { return U.log_pdf(4); }));
    // Uniforme discrète : un dé.
    laws::discrete_uniform<Q> const D({.lower = 1, .upper = 6});
    assert(D.pmf(3) == Q(1, 6) && D.cdf(2) == Q(1, 3) && D.mean() == Q(7, 2) && D.variance() == Q(35, 12));
    assert(D.quantile(Q(1, 3)) == 2 && D.quantile(Q(1, 3) + Q(1, 1000)) == 3);
    // Bernoulli et binomiale : masses exactes.
    laws::bernoulli<Q> const B({.p = Q(1, 3)});
    assert(B.pmf(true) == Q(1, 3) && B.variance() == Q(2, 9) && B.quantile(Q(2, 3)) == false && B.quantile(Q(3, 4)) == true);
    laws::binomial<Q> const N({.trials = 10, .p = Q(1, 3)});
    assert(N.pmf(3) == Q(120) * Q(1, 27) * Q(128, 2187) && N.mean() == Q(10, 3) && N.variance() == Q(20, 9));
    assert(N.cdf(10) == 1 && N.cdf(3) + N.ccdf(3) == 1);
    laws::binomial<> const Nd({.trials = 10, .p = 1.0 / 3});
    for (std::int64_t k = 0; k <= 10; ++k)
        assert(near(double(N.pmf(k)), Nd.pmf(k)));
    assert(N.quantile(Q(1, 2)) == 3 && throws<std::domain_error>([&] { return N.log_pmf(11); }));
    double h = 0;
    for (std::int64_t k = 0; k <= 10; ++k)
        h -= Nd.pmf(k) * std::log(Nd.pmf(k));
    assert(std::fabs(double(N.entropy()) - h) < 1e-14);
    // Géométrique.
    laws::geometric<Q> const G({.p = Q(1, 4)});
    assert(G.pmf(2) == Q(9, 64) && G.cdf(1) == Q(7, 16) && G.mean() == 3 && G.variance() == 12);
    assert(G.quantile(Q(7, 16)) == 1 && G.quantile(Q(1, 2)) == 2 && G.quantile(Q(999, 1000)) == 24);
    assert(near(double(G.entropy()), laws::geometric<>({.p = 0.25}).entropy()));
    // Exponentielle : moments dans P, fonctions réelles, arrondi correct.
    laws::exponential<Q> const E({.rate = Q(1, 2)});
    assert(E.mean() == 2 && E.variance() == 4 && E.scale() == 2);
    assert(near(double(E.cdf(Q(2))), 1 - std::exp(-1.0)));
    assert(double(E.quantile(Q(1, 2))) == double(2 * log(real(2))) && double(E.median()) == double(E.quantile(Q(1, 2))));
    assert(throws<std::domain_error>([&] { return E.quantile(1); }) && throws<std::domain_error>([&] { return E.log_pdf(-1); }));
    assert(double(E.pdf(-1)) == 0);
    laws::exponential<real> const Er({.rate = sqrt(real(2))});
    assert(near(double(Er.mean()), 1 / std::sqrt(2.0)));
    // Normale : densité, répartition, quantile réels, arrondis corrects.
    laws::normal<Q> const Z({.mean = 1, .stddev = Q(1, 2)});
    laws::normal<> const Zd({.mean = 1.0, .stddev = 0.5});
    assert(Z.mean() == 1 && Z.variance() == Q(1, 4) && Z.median() == 1);
    for (Q x : {Q(0), Q(1, 3), Q(1), Q(2), Q(-3)})
        assert(near(double(Z.pdf(x)), Zd.pdf(double(x))) && near(double(Z.cdf(x)), Zd.cdf(double(x))));
    for (Q u : {Q(1, 10), Q(1, 2), Q(9, 10), Q(1, 1000)})
        assert(near(double(Z.quantile(u)), Zd.quantile(double(u))));
    assert(double(Z.quantile(Q(1, 2))) == 1 && double(Z.cdf(Z.quantile(Q(1, 3)))) == double(Q(1, 3)));
    assert(wsl::to_string(laws::normal<Q>().quantile(Q(39, 40)), 30) == "1.95996398454005423552459443052");
    assert(throws<std::domain_error>([&] { return Z.quantile(1); }));
    // Variables de lois rigoureuses : réels exacts (décision 79), lus d'un seul arrondi.
    {
        wsl::random::engines::xoshiro256pp g(79);
        wsl::probability::variable const X{laws::exponential<Q>({.rate = 2})};
        wsl::probability::variable const Y{laws::normal<Q>({.mean = 1, .stddev = Q(1, 2)})};
        wsl::probability::variable const B{laws::bernoulli<Q>({.p = Q(1, 3)})};
        wsl::probability::variable const K{laws::binomial<Q>({.trials = 10, .p = Q(1, 3)})};
        static_assert(std::is_same_v<decltype(X(g)), real> && std::is_same_v<decltype(K(g)), std::int64_t>);
        auto const w = wsl::probability::outcome(g);
        real const x = X(w);
        assert(double(X(w)) == double(x) && double((X - X)(w)) == 0 && double(x) > 0);   // une valeur par issue
        double sx = 0, sy = 0, sb = 0, sk = 0;
        int const n = 400;
        for (int i = 0; i < n; ++i)
        {
            sx += double(X(g));
            sy += double(Y(g));
            sb += B(g);
            sk += double(K(g));
        }
        assert(std::fabs(sx / n - 0.5) < 0.1 && std::fabs(sy / n - 1) < 0.1 && std::fabs(sb / n - 1.0 / 3) < 0.1 && std::fabs(sk / n - 10.0 / 3) < 0.4);
        // Une expression de variables rigoureuses : réelle, exacte.
        real const z = (X * Y + exp(X))(w);
        assert(std::fabs(double(z) - (double(x) * double(Y(w)) + std::exp(double(x)))) < 1e-12 * (1 + std::fabs(double(z))));
    }
    // Paramètres hors du domaine.
    assert(throws<std::domain_error>([] { return laws::bernoulli<Q>({.p = Q(3, 2)}); }));
    assert(throws<std::domain_error>([] { return laws::exponential<Q>({.rate = -1}); }));
    std::puts("probability.rigorous : OK");
}
