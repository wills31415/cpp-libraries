// Étiquettes : modes
// wsl::mdarray, reproductibilité (design/mdarray.md, I9 ; design/interfaces.md, décision 51) :
// à build égal, mêmes bits ; empreinte attendue vérifiée sur les cibles sans fma (avec fma, la
// fusion est permise) ; calcul constexpr avec des fonctions de wsl.

#include <wsl/mdarray.hpp>

#include <bit>
#include <cinttypes>
#include <cstddef>
#include <cstdint>
#include <cstdio>

namespace
{
    // Empreinte attendue sans fma (un changement voulu d'algorithme la change : rupture, au
    // CHANGELOG ; un changement sur une seule configuration sans fma est un bug).
    constexpr std::uint64_t expected = 0xf33b15d552bca1bcULL;

    using V = wsl::mdarray<double, wsl::dims<1>>;
    using M = wsl::mdarray<double, wsl::dims<2>>;

    struct fingerprint
    {
        std::uint64_t h = 0xcbf29ce484222325ULL;
        void add(double x)
        {
            auto const b = std::bit_cast<std::uint64_t>(x);
            for (int k = 0; k < 8; ++k)
            {
                h ^= (b >> (8 * k)) & 0xff;
                h *= 0x100000001b3ULL;
            }
        }
        template <class A>
        void add_all(A const& a)
        {
            for (double x : a)
                add(x);
        }
    };

    std::uint64_t compute()
    {
        auto [i, j, k] = wsl::axis<3>();
        M A(5, 6), B(6, 4), C(5, 4);
        V x(6), b(5), y(5), s6(6);
        for (std::size_t p = 0; p < 5; ++p)
        {
            b[p] = (double(p) + 0.5) / 3.0;
            for (std::size_t q = 0; q < 6; ++q)
                A[p, q] = (double(p) + 1) * (double(q) + 2) / 13.0;
        }
        for (std::size_t p = 0; p < 6; ++p)
        {
            x[p] = (double(p) + 1) / 7.0;
            for (std::size_t q = 0; q < 4; ++q)
                B[p, q] = (double(q) - double(p)) / 11.0;
        }
        fingerprint f;
        C[i, k] = A[i, j] * B[j, k];
        f.add_all(C);
        y[i] = A[i, j] * x[j] + b[i];
        f.add_all(y);
        double const n = sqrt(x[i] * x[i]);
        f.add(n);
        s6[i] = exp(x[i]) / sum(j)(exp(x[j]));
        f.add_all(s6);
        V z = exp(x) * log1p(x) + hypot(x, x * 2) / pow(x, 1.5);
        f.add_all(z);
        V big(1000);
        for (std::size_t p = 0; p < 1000; ++p)
            big[p] = 1.0 / (double(p) + 3.0);
        f.add(sum(big * big + 0.1 * big));
        double const q = x[i] * A[k, i] * b[k];
        f.add(q);
        return f.h;
    }

    // Calcul à la compilation (fonctions de wsl, constexpr).
    constexpr bool compile_time()
    {
        auto [i, j] = wsl::axis<2>();
        wsl::mdarray<double, wsl::extents<std::size_t, 3>> x{}, y{};
        x[0] = 3;
        x[1] = 4;
        double const n = sqrt(x[i] * x[i]);
        y[i] = exp(x[i] * 0) + x[j] * x[j] * 0;
        return n == 5 && y[2] == 1;
    }
    static_assert(compile_time());

    // Les étiquettes (décision 52) : exp(x, wsl::exact) est ef::exp(x, wsl::exact) élément par
    // élément ; sans étiquette, le défaut du projet (approché ici).
    bool tagged()
    {
        auto [i] = wsl::axis<1>();
        V x(9), a(9), e(9), w(9);
        for (std::size_t p = 0; p < 9; ++p)
            x[p] = 0.37 * double(p) - 1.1;
        a = exp(x);
        e = exp(x, wsl::exact) + pow(x * x, 0.5, wsl::exact);
        w[i] = hypot(x[i], 2.0, wsl::exact) - erf(x[i], wsl::approximate);
        namespace ef = wsl::elementary_functions;
        namespace sf = wsl::special_functions;
        for (std::size_t p = 0; p < 9; ++p)
            if (a[p] != ef::exp(x[p]) || e[p] != ef::exp(x[p], wsl::exact) + ef::pow(x[p] * x[p], 0.5, wsl::exact)
                || w[p] != ef::hypot(x[p], 2.0, wsl::exact) - sf::erf(x[p], wsl::approximate))
                return false;
        return true;
    }
}

int main()
{
    std::uint64_t const r = compute();
    std::printf("mdarray.reproducibility : empreinte 0x%016" PRIx64 "\n", r);
    if (compute() != r)
    {
        std::puts("deux calculs du même build diffèrent");
        return 1;
    }
    if (!wsl::floating_point_arithmetic::detail::hardware_fma && r != expected)
    {
        std::printf("empreinte attendue 0x%016" PRIx64 "\n", expected);
        return 1;
    }
    if (!tagged())
    {
        std::puts("fonctions étiquetées : différentes de ef et sf");
        return 1;
    }
    std::puts("mdarray.reproducibility : OK");
}
