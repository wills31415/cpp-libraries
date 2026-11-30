// wsl::mdarray, sommes exactes (design/interfaces.md, décision 52) : sum(x, wsl::exact),
// sum(j, wsl::exact)(…), produits de deux facteurs sans erreur, un seul arrondi ; comparées
// à l'accumulateur long, et indépendantes de l'ordre des termes.
#include <wsl/mdarray.hpp>

#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>

namespace
{
    using V = wsl::mdarray<double, wsl::dims<1>>;
    using M = wsl::mdarray<double, wsl::dims<2>>;
    using wsl::floating_point_arithmetic::detail::long_accumulator;

    bool same(double a, double b) { return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b); }

    void cancellation()
    {
        V x(4);
        x[0] = 1e308;
        x[1] = 1.0;
        x[2] = -1e308;
        x[3] = 0x1p-60;
        assert(sum(x, wsl::exact) == 1.0 && sum(x, wsl::approximate) != 1.0);
        auto [j] = wsl::axis<1>();
        assert(sum(j, wsl::exact)(x[j]) == 1.0);
        static_assert([] {
            wsl::mdarray<double, wsl::extents<std::size_t, 3>> y{};
            y[0] = 1e308;
            y[1] = 1.0;
            y[2] = -1e308;
            return sum(y, wsl::exact) == 1.0;
        }());
    }

    // Produits scalaires : produits sans erreur, une seule somme arrondie ; mêmes bits par les
    // deux mondes et dans tout ordre des termes.
    void dot_products()
    {
        std::mt19937_64 g(67);
        std::uniform_real_distribution<double> u(-1, 1);
        for (int c = 0; c < 200; ++c)
        {
            std::size_t const n = 1 + g() % 500;
            V x(n), y(n), xr(n), yr(n);
            long_accumulator reference;
            for (std::size_t k = 0; k < n; ++k)
            {
                x[k] = std::ldexp(u(g), static_cast<int>(g() % 80) - 40);
                y[k] = std::ldexp(u(g), static_cast<int>(g() % 80) - 40);
                reference.add_product(x[k], y[k]);
            }
            for (std::size_t k = 0; k < n; ++k)
            {
                xr[k] = x[n - 1 - k];
                yr[k] = y[n - 1 - k];
            }
            double const want = reference.rounded();
            auto [i] = wsl::axis<1>();
            assert(same(sum(x * y, wsl::exact), want));
            assert(same(sum(i, wsl::exact)(x[i] * y[i]), want));
            assert(same(sum(i, wsl::exact)(xr[i] * yr[i]), want));
        }
    }

    // Produit matrice-vecteur exact, ligne par ligne.
    void matrix_vector()
    {
        std::mt19937_64 g(5);
        std::uniform_real_distribution<double> u(-1, 1);
        std::size_t const n = 37, m = 300;
        M A(n, m);
        V x(m), y(n);
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < m; ++q)
                A[p, q] = u(g);
        for (std::size_t q = 0; q < m; ++q)
            x[q] = u(g);
        auto [i, j] = wsl::axis<2>();
        y[i] = sum(j, wsl::exact)(A[i, j] * x[j]);
        for (std::size_t p = 0; p < n; ++p)
        {
            long_accumulator s;
            for (std::size_t q = 0; q < m; ++q)
                s.add_product(A[p, q], x[q]);
            assert(same(y[p], s.rounded()));
        }
    }

    // Termes qui ne sont pas un produit de deux facteurs : chacun calculé (ses arrondis à lui),
    // puis sommé exactement.
    void general_terms()
    {
        V x(64);
        for (std::size_t k = 0; k < 64; ++k)
            x[k] = 1.0 / double(k + 1);
        auto [j] = wsl::axis<1>();
        long_accumulator s;
        for (std::size_t k = 0; k < 64; ++k)
            s.add(x[k] * x[k] + 1.0);
        assert(same(sum(j, wsl::exact)(x[j] * x[j] + 1.0), s.rounded()));
        wsl::mdarray<float, wsl::dims<1>> f(3);
        f[0] = 1.0f;
        f[1] = 0x1p-24f;
        f[2] = 0x1p-60f;
        assert(sum(f, wsl::exact) == 1.0f + 0x1p-23f);   // un seul arrondi, vers float
    }
}

// Longue somme (grand superaccumulateur au-delà de 16384 termes) : mêmes bits que le petit.
static void long_sum()
{
    std::mt19937_64 g(71);
    std::uniform_real_distribution<double> u(-1, 1);
    V x(40000);
    long_accumulator s;
    for (std::size_t k = 0; k < x.size(); ++k)
    {
        x[k] = std::ldexp(u(g), static_cast<int>(g() % 100) - 50);
        s.add(x[k]);
    }
    assert(same(sum(x, wsl::exact), s.rounded()));
    // Produits scalaires longs : grand accumulateur, produits par two_product quand ils sont exacts.
    V y(x.size());
    long_accumulator d;
    for (std::size_t k = 0; k < x.size(); ++k)
    {
        y[k] = std::ldexp(u(g), static_cast<int>(g() % 100) - 50);
        d.add_product(x[k], y[k]);
    }
    auto [i] = wsl::axis<1>();
    assert(same(sum(x * y, wsl::exact), d.rounded()) && same(sum(i, wsl::exact)(x[i] * y[i]), d.rounded()));
}

int main()
{
    long_sum();
    cancellation();
    dot_products();
    matrix_vector();
    general_terms();
    std::puts("mdarray.exact_sums : OK");
}
