// wsl::mdarray sous WSL_EXACT (design/interfaces.md, décision 52) : les sommes, implicites
// comprises, sont exactes (produits de deux facteurs sans erreur, un seul arrondi). Un
// exécutable à part : le défaut doit être le même dans tout un programme.
#define WSL_EXACT 1
#include <wsl/mdarray.hpp>

#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <random>

namespace
{
    using V = wsl::mdarray<double, wsl::dims<1>>;
    using M = wsl::mdarray<double, wsl::dims<2>>;
    using wsl::floating_point_arithmetic::detail::long_accumulator;

    bool same(double a, double b) { return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b); }
}

int main()
{
    std::mt19937_64 g(68);
    std::uniform_real_distribution<double> u(-1, 1);
    std::size_t const n = 23, m = 301, p = 9;
    M A(n, m), B(m, p), C(n, p);
    V x(m), y(n), z(n);
    for (std::size_t r = 0; r < n; ++r)
        for (std::size_t q = 0; q < m; ++q)
            A[r, q] = std::ldexp(u(g), static_cast<int>(g() % 60) - 30);
    for (std::size_t q = 0; q < m; ++q)
    {
        x[q] = u(g);
        for (std::size_t c = 0; c < p; ++c)
            B[q, c] = u(g);
    }
    auto [i, j, k] = wsl::axis<3>();
    y[i] = A[i, j] * x[j];                 // produit matrice-vecteur, implicite
    C[i, k] = A[i, j] * B[j, k];           // produit matriciel, implicite
    z[i] = 2.0 * (A[i, j] * x[j]) + 1.0;   // une somme dans une expression
    for (std::size_t r = 0; r < n; ++r)
    {
        long_accumulator s;
        for (std::size_t q = 0; q < m; ++q)
            s.add_product(A[r, q], x[q]);
        assert(same(y[r], s.rounded()));
        assert(same(z[r], 2.0 * s.rounded() + 1.0));
        for (std::size_t c = 0; c < p; ++c)
        {
            long_accumulator t;
            for (std::size_t q = 0; q < m; ++q)
                t.add_product(A[r, q], B[q, c]);
            assert(same(C[r, c], t.rounded()));
        }
    }
    // Entièrement liée : un scalaire.
    double const dot = x[j] * x[j];
    long_accumulator d;
    for (std::size_t q = 0; q < m; ++q)
        d.add_product(x[q], x[q]);
    assert(same(dot, d.rounded()));
    // Tableaux entiers : sum(x) exacte par défaut.
    V w(3);
    w[0] = 1e308;
    w[1] = 1.0;
    w[2] = -1e308;
    assert(sum(w) == 1.0 && sum(j)(w[j]) == 1.0);
    std::puts("mdarray.exact_default : OK");
}
