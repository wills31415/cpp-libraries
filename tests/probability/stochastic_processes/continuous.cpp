// Délai : 300
// Processus de wsl::random en temps continu (option B : exacts point par point) : sommes
// paresseuses exactes (contrôle par raffinement), brownien, pont, Ornstein–Uhlenbeck,
// brownien géométrique, Poisson (homogène, inhomogène, composé), chaîne de Markov en temps
// continu, marches à pas réels ; Kolmogorov–Smirnov et χ² contre les lois exactes,
// contrat de préfixe, empreintes.

#include <wsl/probability.hpp>
#include <wsl/random.hpp>

#include <algorithm>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <ranges>
#include <stdexcept>
#include <vector>

// Les noms de l'ancien wsl::random, réunis (refonte, étape 5a) : moteurs, primitives, lois,
// processus, mesures de référence.
namespace wr
{
    using namespace wsl::random;
    using namespace wsl::random::engines;
    using namespace wsl::probability;
    using namespace wsl::probability::laws;
    using namespace wsl::probability::stochastic_processes;
    using namespace wsl::probability::stochastic_processes::processes;
    namespace detail = wsl::probability::detail;

    // Le tirage natif, l'ancien défaut (exact pour une loi exacte, son seul tirage sinon) :
    // celui que mesurent les empreintes de ces tests.
    template <class X, class G>
    constexpr auto native(X const& x, G& g)
    {
        if constexpr (requires { wsl::probability::detail::native_sample(x, g); })
            return wsl::probability::detail::native_sample(x, g);
        else if constexpr (requires { x.law(); })
            return wsl::probability::detail::native_sample(x.law(), g);
        else
            return x(g, wsl::exact);
    }
    template <class X, class G>
    constexpr auto native(X const& x, std::size_t n, G& g)
    {
        std::vector<decltype(native(x, g))> out;
        out.reserve(n);
        for (std::size_t i = 0; i < n; ++i)
            out.push_back(native(x, g));
        return out;
    }
}


namespace
{
    namespace d = wsl::probability::detail;

    struct fnv1a
    {
        std::uint64_t value = 0xcbf29ce484222325;
        void add(std::uint64_t bits)
        {
            for (int i = 0; i < 8; ++i)
            {
                value ^= (bits >> (8 * i)) & 0xff;
                value *= 0x100000001b3;
            }
        }
    };

    template <class F>
    std::uint64_t fingerprint(F f, int count = 1 << 9)
    {
        fnv1a h;
        for (int i = 0; i < count; ++i)
            f(h);
        return h.value;
    }

    bool check(char const* name, std::uint64_t actual, std::uint64_t expected)
    {
        bool const ok = actual == expected;
        std::printf("%-22s %016llx %s\n", name, static_cast<unsigned long long>(actual), ok ? "ok" : "DIFFÉRENTE de l'empreinte attendue");
        std::fflush(stdout);
        return ok;
    }

    std::uint64_t bits(double x) { return std::bit_cast<std::uint64_t>(x); }

    template <class F>
    bool throws_domain_error(F f)
    {
        try { f(); } catch (std::domain_error const&) { return true; }
        return false;
    }

    // √n · écart maximal de la répartition empirique de v à F, < 1,95 au seuil de 0,1 %.
    template <class F>
    double kolmogorov_smirnov(std::vector<double> v, F F_)
    {
        std::ranges::sort(v);
        double worst = 0, n = double(v.size());
        for (std::size_t i = 0; i < v.size(); ++i)
        {
            double const f = F_(v[i]);
            worst = std::max({worst, std::abs(f - double(i) / n), std::abs(f - double(i + 1) / n)});
        }
        return worst * std::sqrt(n);
    }

    template <class L>
    double ks_against(std::vector<double> const& v, L const& law) { return kolmogorov_smirnov(v, [&](double x) { return double(wr::cdf(law, x)); }); }
}

int main()
{
    wr::xoshiro256pp g(20261118);
    constexpr int n = 20000;

    // ---- Sommes paresseuses : arrondi correct, contrôlé par raffinement ---------------------
    {
        int bad = 0;
        for (int trial = 0; trial < 1500; ++trial)
        {
            d::lazy_sum s;
            int const m = 1 + int(wr::uniform_below(30, g));
            for (int i = 0; i < m; ++i)
                switch (wr::uniform_below(4, g))
                {
                case 0: s.add(d::lazy_sample(wr::normal({.mean = 0.3, .stddev = 1e-3 * (i + 1)}), g), g); break;
                case 1: s.add(d::lazy_sample(wr::exponential({.rate = 2.5}), g), g); break;
                case 2: s.add(d::lazy_sample(wr::laplace({.location = -1.0, .scale = 0.7}), g), g); break;
                default: s.add(d::lazy_sample(wr::uniform({.lower = -2.0, .upper = 3.0}), g), g); break;
                }
            d::dyadic_value const offset = d::to_dyadic(trial % 3 == 0 ? 0.0 : -0.3 * m);   // compensations
            d::dyadic_value const alpha = d::to_dyadic(trial % 2 ? 0.5 : 0.0), beta = d::to_dyadic(trial % 5 == 0 ? -1.0 / 3 : 1.0);
            std::size_t const k = std::size_t(m) / 2;
            double const r = s.rounded<double>(g, offset, alpha, k, beta);
            float const rf = s.rounded<float>(g, offset, alpha, k, beta);
            bad += !s.confirms(g, r, 2, offset, alpha, k, beta) || !s.confirms(g, rf, 0, offset, alpha, k, beta);
        }
        assert(bad == 0);
        int tight = 0;                                                       // valeur visée à un milieu de deux doubles
        for (int trial = 0; trial < 300; ++trial)
        {
            d::lazy_sum s;
            for (int i = 0; i < 5; ++i)
                s.add(d::lazy_sample(wr::normal({.mean = 0.0, .stddev = 1.0}), g), g);
            double const v = s.rounded(g);
            d::dyadic_value const half = d::to_dyadic((std::nextafter(v, INFINITY) - v) / 2);
            double const r = s.rounded<double>(g, half, {}, 0, d::to_dyadic(1.0));
            tight += !s.confirms(g, r, 2, half, {}, 0, d::to_dyadic(1.0));
        }
        assert(tight == 0);
    }

    // ---- Mouvement brownien --------------------------------------------------------------
    {
        wr::brownian_motion const B({.drift = 0.5, .volatility = 2.0, .start = 1.0});
        // Contrat de préfixe : trajectoire à pas 1/4 = grille {0, 1/4, …}.
        for (std::size_t k : {1, 5, 40})
        {
            wr::xoshiro256pp a(7), b(7);
            std::vector<double> times;
            for (std::size_t i = 0; i < k; ++i)
                times.push_back(0.25 * double(i));
            auto const grid = wr::native(B.on_grid(times), a);
            std::vector<double> lazy;
            for (auto [t, v] : wsl::probability::detail::trajectory(B, b, {.step = 0.25}) | std::views::take(k))
                lazy.push_back(v);
            assert(grid == lazy && a() == b());
        }
        std::vector<double> at1, increments;
        for (int i = 0; i < n; ++i)
        {
            auto const x = wr::native(B.on_grid({1.0, 3.0}), g);
            at1.push_back(x[0]);
            increments.push_back(x[1] - x[0]);
        }
        assert(ks_against(at1, B.at(1.0)) < 1.95);
        assert(ks_against(increments, wr::normal({.mean = 1.0, .stddev = 2.0 * std::sqrt(2.0)})) < 1.95);   // accroissement indépendant
        assert(wr::native(B.on_grid({0.0}), g)[0] == 1.0);
        std::vector<double> fast;
        for (int i = 0; i < n; ++i)
        {
            double last = 0;
            for (auto [t, v] : wsl::probability::detail::trajectory(B, g, {.step = 0.5}) | std::views::take(3))
                last = v;
            fast.push_back(last);
        }
        assert(ks_against(fast, B.at(1.0)) < 1.95);
        assert(throws_domain_error([] { wr::brownian_motion X({.volatility = 0.0}); }) && throws_domain_error([&] { (void)B.on_grid({1.0, 0.5}); }));
    }

    // ---- Pont brownien, Ornstein–Uhlenbeck, brownien géométrique -------------------------------
    {
        wr::brownian_bridge const D({.from = {0, 1}, .to = {2, -1}, .volatility = 1.5});
        std::vector<double> mid;
        for (int i = 0; i < n; ++i)
        {
            auto const x = wr::native(D.on_grid({0.0, 0.5, 2.0}), g);
            assert(x[0] == 1 && x[2] == -1);                                 // extrémités exactes
            mid.push_back(x[1]);
        }
        assert(ks_against(mid, D.at(0.5)) < 1.95);
        wr::ornstein_uhlenbeck const O({.theta = 1.5, .mean = 1.0, .volatility = 0.8, .start = -2.0});
        std::vector<double> o1, o5;
        for (int i = 0; i < n; ++i)
        {
            auto const x = wr::native(O.on_grid({0.4, 5.0}), g);
            o1.push_back(x[0]);
            o5.push_back(x[1]);
        }
        assert(ks_against(o1, O.at(0.4)) < 1.95 && ks_against(o5, O.at(5.0)) < 1.95 && ks_against(o5, O.stationary()) < 1.95);
        std::vector<double> lazy;
        wr::xoshiro256pp a(3), b(3);
        for (auto [t, v] : wsl::probability::detail::trajectory(O, a, {.step = 0.5}) | std::views::take(4))
            lazy.push_back(v);
        assert(lazy == wr::native(O.on_grid({0.0, 0.5, 1.0, 1.5}), b));
        assert(throws_domain_error([&] { (void)wr::native(O.on_grid({300.0}), g); }));   // θ t > 350
        wr::geometric_brownian_motion const S({.drift = 0.05, .volatility = 0.2, .start = 100});
        std::vector<double> s1;
        for (int i = 0; i < n; ++i)
            s1.push_back(wr::native(S.on_grid({1.0}), g)[0]);
        assert(ks_against(s1, S.at(1.0)) < 1.95);
    }

    // ---- Processus de Poisson -----------------------------------------------------------------
    {
        wr::poisson_process const N({.rate = 2.0});
        std::vector<double> gaps;
        std::vector<int> counts(40, 0);
        for (int i = 0; i < n; ++i)
        {
            auto const t = wr::native(N.on(3.0), g);
            assert(std::ranges::is_sorted(t) && (t.empty() || t.back() <= 3.0));
            ++counts[std::min<std::size_t>(t.size(), 39)];
            if (t.size() >= 2)
                gaps.push_back(t[1] - t[0]);
        }
        double chi = 0;
        int classes = 0;
        for (int k = 0; k < 39; ++k)                                         // χ² de N(3) contre poisson(6)
        {
            double const e = n * wr::pmf(N.at(3.0), k);
            if (e < 20)
                continue;
            chi += (counts[k] - e) * (counts[k] - e) / e;
            ++classes;
        }
        assert((chi - (classes - 1)) / std::sqrt(2.0 * (classes - 1)) < 4);
        std::vector<double> first;
        for (int i = 0; i < n; ++i)
            for (double t : wsl::probability::detail::trajectory(N, g) | std::views::take(1))
                first.push_back(t);
        assert(ks_against(first, wr::exponential({.rate = 2.0})) < 1.95);
        wr::inhomogeneous_poisson_process const M([](double t) { return 1 + std::sin(t); }, 2.0);
        double total = 0;
        for (int i = 0; i < 4000; ++i)
            total += double(wr::native(M.on(5.0), g).size());
        double const expected = 5 + (1 - std::cos(5.0));                    // ∫₀⁵ (1 + sin t) dt
        assert(std::abs(total / 4000 - expected) < 0.15);
        wr::compound_poisson const C(2.0, wr::exponential({.rate = 0.5}));
        double s = 0;
        for (int i = 0; i < 4000; ++i)
        {
            double value = 0;
            for (auto [t, v] : wsl::probability::detail::trajectory(C, g) | std::views::take_while([](auto p) { return p.first <= 3.0; }))
                value = v;
            s += value;
        }
        assert(std::abs(s / 4000 - C.mean(3.0)) < 0.35 && C.mean(3.0) == 12 && C.variance(3.0) == 48);
        wr::compound_poisson const A(1.0, wr::gamma({.rate = 1.0, .shape = 2.0}));   // sauts non paresseux
        static_assert(decltype(A)::sampling == wr::exactness::approximate && wr::compound_poisson<wr::normal<>>::sampling == wr::exactness::exact);
    }

    // ---- Chaîne de Markov en temps continu ------------------------------------------------------
    {
        wr::continuous_markov_chain const Q({.generator = {{-1, 1, 0}, {2, -3, 1}, {0, 0.5, -0.5}}, .start = 0});
        std::vector<int> counts(3, 0);
        for (int i = 0; i < n; ++i)
        {
            std::size_t state = 0;
            for (auto [t, x] : wsl::probability::detail::trajectory(Q, g) | std::views::take_while([](auto p) { return p.first <= 1.5; }))
                state = x;
            ++counts[state];
        }
        auto const law = Q.at(1.5);
        double chi = 0;
        for (std::size_t k = 0; k < 3; ++k)
        {
            double const e = n * wr::pmf(law, k);
            chi += (counts[k] - e) * (counts[k] - e) / e;
        }
        assert(chi < 13.8);                                                  // 2 ddl, 0,1 %
        wr::continuous_markov_chain const T({.generator = {{-1, 1}, {0, 0}}, .start = 0});   // absorbant
        std::vector<std::pair<double, std::size_t>> path;
        for (auto p : wsl::probability::detail::trajectory(T, g) | std::views::take(4))
            path.push_back(p);
        assert(path[1].second == 1 && path[2].first == INFINITY && path[3].second == 1);
        assert(throws_domain_error([] { wr::continuous_markov_chain X({.generator = {{-1, 2}, {1, -1}}, .start = 0}); }));
    }

    // ---- Marches à pas réels ------------------------------------------------------------------
    {
        wr::random_walk const W(wr::normal({.mean = 0.0, .stddev = 1.0}));
        std::vector<double> x10, e5;
        for (int i = 0; i < n; ++i)
            x10.push_back(wr::native(W.steps(10), g).back());
        assert(ks_against(x10, wr::normal({.mean = 0.0, .stddev = std::sqrt(10.0)})) < 1.95);
        wr::random_walk const E(wr::exponential({.rate = 2.0}));
        for (int i = 0; i < n; ++i)
            e5.push_back(wr::native(E.steps(5), g).back());
        assert(ks_against(e5, wr::gamma({.rate = 2.0, .shape = 5.0})) < 1.95);   // somme exacte d'exponentielles
        wr::random_walk const G(wr::gamma({.rate = 1.0, .shape = 2.0}), {.start = 1.0});   // pas non paresseux
        double s = 0;
        for (int i = 0; i < 4000; ++i)
            s += wr::native(G.steps(4), g).back();
        assert(std::abs(s / 4000 - 9) < 0.15);
    }

    // ---- Empreintes ----------------------------------------------------------------
    bool ok = true;
    {
        wr::xoshiro256pp x(42);
        auto const take = [&](fnv1a& h, auto&& view) { for (auto v : view) { if constexpr (requires { v.first; }) { h.add(bits(double(v.first))); h.add(bits(double(v.second))); } else h.add(bits(double(v))); } };
        wr::brownian_motion const B({.drift = 0.1, .volatility = 1.3});
        wr::ornstein_uhlenbeck const O({.theta = 0.7, .mean = 1.0, .volatility = 0.5, .start = 0.0});
        ok &= check("brownian", fingerprint([&](fnv1a& h) { take(h, wsl::probability::detail::trajectory(B, x, {.step = 0.1}) | std::views::take(20)); }), 0x74f897663e90c36e);
        ok &= check("bridge", fingerprint([&](fnv1a& h) { for (double v : wr::detail::sample(wr::brownian_bridge({.from = {0, 0}, .to = {1, 1}}).on_grid({0.1, 0.4, 0.9}), x)) h.add(bits(v)); }), 0x637ed1f3e7bb1e29);
        ok &= check("ornstein_uhlenbeck", fingerprint([&](fnv1a& h) { take(h, wsl::probability::detail::trajectory(O, x, {.step = 0.25}) | std::views::take(20)); }), 0xc1712e764addec70);
        ok &= check("poisson", fingerprint([&](fnv1a& h) { take(h, wsl::probability::detail::trajectory(wr::poisson_process({.rate = 3.0}), x) | std::views::take(20)); }), 0x05e3b438010ccb3a);
        ok &= check("compound_poisson", fingerprint([&](fnv1a& h) { take(h, wsl::probability::detail::trajectory(wr::compound_poisson(1.5, wr::laplace({.location = 0.0, .scale = 1.0})), x) | std::views::take(10)); }), 0x20e17e9986f507f7);
        wr::continuous_markov_chain const Q({.generator = {{-1, 1, 0}, {2, -3, 1}, {0, 0.5, -0.5}}, .start = 0});
        ok &= check("continuous_markov", fingerprint([&](fnv1a& h) { take(h, wsl::probability::detail::trajectory(Q, x) | std::views::take(10)); }), 0xa46709f22568617a);
        ok &= check("real_walk", fingerprint([&](fnv1a& h) { take(h, wsl::probability::detail::trajectory(wr::random_walk(wr::uniform({.lower = -1.0, .upper = 2.0})), x) | std::views::take(20)); }), 0x96f2cfeff63723cb);
    }
    assert(ok);
    // ---- Sommes paresseuses à √v irrationnel commun (normales données par leur variance) ------
    {
        int bad = 0;
        for (int trial = 0; trial < 1500; ++trial)
        {
            d::lazy_sum s;
            int const m = 1 + int(wr::uniform_below(30, g));
            double const v = trial % 2 ? 2e-6 : 3.0;                        // √v irrationnel, une variance par somme
            for (int i = 0; i < m; ++i)
                switch (wr::uniform_below(4, g))
                {
                case 0: s.add(d::lazy_sample(wr::normal({.mean = 0.3, .variance = v}), g), g); break;
                case 1: s.add(d::lazy_sample(wr::exponential({.rate = 2.5}), g), g); break;
                case 2: s.add(d::lazy_sample(wr::normal({.mean = -1.0, .stddev = 0.25}), g), g); break;
                default: s.add(d::lazy_sample(wr::uniform({.lower = -2.0, .upper = 3.0}), g), g); break;
                }
            d::dyadic_value const offset = d::to_dyadic(trial % 3 == 0 ? 0.0 : -0.3 * m);   // compensations
            d::dyadic_value const alpha = d::to_dyadic(trial % 2 ? 0.5 : 0.0), beta = d::to_dyadic(trial % 5 == 0 ? -1.0 / 3 : 1.0);
            std::size_t const k = std::size_t(m) / 2;
            double const r = s.rounded<double>(g, offset, alpha, k, beta);
            float const rf = s.rounded<float>(g, offset, alpha, k, beta);
            bad += !s.confirms(g, r, 2, offset, alpha, k, beta) || !s.confirms(g, rf, 0, offset, alpha, k, beta);
        }
        assert(bad == 0);
        // une seule racine par somme
        assert(throws_domain_error([&] {
            d::lazy_sum s;
            s.add(d::lazy_sample(wr::normal({.variance = 2.0}), g), g);
            s.add(d::lazy_sample(wr::normal({.variance = 3.0}), g), g);
        }));
        // marche à pas N(μ, v) : position au pas 5 de loi N(5μ, 5v), tirage exact
        wr::random_walk const W(wr::normal({.mean = 0.2, .variance = 2.0}));
        std::vector<double> values;
        for (int i = 0; i < n; ++i)
            values.push_back(wr::native(W.steps(5), g).back());
        wr::normal const N5({.mean = 1.0, .variance = 10.0});
        assert(kolmogorov_smirnov(values, [&](double t) { return N5.cdf(t); }) < 1.95);
    }
    std::printf("test_random_continuous : ok\n");
    // ---- Processus à sauts comme variables : trajectoire de l'issue, convention càdlàg (décision 81)
    {
        wsl::random::engines::xoshiro256pp g(81);
        wsl::probability::variable const N{wr::poisson_process({.rate = 3.0})};
        auto const w = wsl::probability::outcome(g);
        auto const path = N(w);
        double const t3 = path[2], t1 = path[0];                             // dans n'importe quel ordre
        assert(t1 < path[1] && path[1] < t3 && N(w)[0] == t1 && N(w)[2] == t3);
        // N(t) = #{k : T_k <= t} : continue à droite, le saut en T_k compris.
        assert(path.count(0) == 0 && path.count(t1) == 1 && path.count(std::nextafter(t1, 0.0)) == 0 && path.count(t3) == 3);
        double mean = 0;
        for (int i = 0; i < 2000; ++i)
            mean += double(N(g).count(2.0));
        assert(std::abs(mean / 2000 - 6.0) < 0.3);                          // E N(2) = λ t
    }
    // ---- Brownien géométrique, pont, Ornstein–Uhlenbeck comme variables (décision 81) ----------
    {
        namespace sp2 = wsl::probability::stochastic_processes;
        wsl::random::engines::xoshiro256pp g(810);
        auto const w = wsl::probability::outcome(g);
        wsl::probability::variable const S{sp2::processes::geometric_brownian_motion({.drift = 0.05, .volatility = 0.2, .start = 100})};
        wsl::probability::variable const D{sp2::processes::brownian_bridge({.from = {0, 0}, .to = {1, 2}})};
        wsl::probability::variable const O{sp2::processes::ornstein_uhlenbeck({.theta = 1, .mean = 0, .volatility = 1, .start = 2})};
        auto const s = S(w);
        auto const d = D(w);
        assert(s(0.0) == 100 && s(0.5) > 0 && s(0.5) == S(w)(0.5) && static_cast<double>(s.exact(0.5)) > 0 && static_cast<double>(s.exact(0.0)) == 100);
        assert(d(0.0) == 0 && d(1.0) == 2 && static_cast<double>(d.exact(1.0)) == 2 && d(0.25) == D(w)(0.25));
        assert(O(w)(0.0) == 2 && O(w)(0.7) == O(w)(0.7));
    }
    // ---- Le mouvement brownien comme variable (décisions 73, 79, 80) ----------------------------
    {
        namespace sp = wsl::probability::stochastic_processes;
        wsl::random::engines::xoshiro256pp g(73);
        wsl::probability::variable const B{sp::processes::brownian_motion({.drift = 0.5, .volatility = 2.0, .start = 1.0})};
        auto const w = wsl::probability::outcome(g);
        auto const path = B(w);                                              // la trajectoire de l'issue
        // Lisible dans n'importe quel ordre : la même valeur en t.
        double const a = path(0.75), b = path(0.3), c = path(5.5);
        assert(path(0.3) == b && path(5.5) == c && path(0.75) == a && path(0) == 1.0);
        assert(B(w)(0.75) == a);
        // B.at(t) : la variable réelle B_t, dans la même trajectoire.
        auto const B1 = B.at(1.0), Bh = B.at(0.5);
        assert(Bh(w) == path(0.5) && B1(w) == path(1.0));                     // sans étiquette : approché
        assert(B.at(0.5).id() == Bh.id() && Bh.id() != B1.id() && Bh.stream_id() == B1.stream_id());
        // Par la structure : Var(B₁ − B_½) = σ² (1 − ½), Cov(B_½, B₁) = σ² min(½, 1), E[B₁] = 1 + 0,5.
        assert(wsl::probability::Var(B1 - Bh) == 4 * 0.5 && wsl::probability::Cov(Bh, B1) == 4 * 0.5 && wsl::probability::E(B1) == 1.5);
        // Exact aux instants dyadiques (tout double) : l'arrondi du réel exact, une valeur par issue.
        double const e = B1(w, wsl::exact);
        assert(e == static_cast<double>(path.exact(1.0)));                   // approché et exact : égaux en loi seulement
        assert((B1 - Bh)(w, wsl::exact) == static_cast<double>(path.exact(1.0) - path.exact(0.5)));
        // Accroissements indépendants, de variance σ² Δt : estimation empirique.
        double s = 0, q = 0, cross = 0;
        int const n = 4000;
        for (int i = 0; i < n; ++i)
        {
            auto const v = wsl::probability::outcome(g);
            double const x = B.at(0.25)(v) - 1 - 0.125, y = (B.at(1.0) - B.at(0.25))(v) - 0.375;
            s += x * x;
            q += y * y;
            cross += x * y;
        }
        assert(std::abs(s / n - 4 * 0.25) < 0.1 && std::abs(q / n - 4 * 0.75) < 0.25 && std::abs(cross / n) < 0.15);
    }
}
