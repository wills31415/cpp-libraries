// wsl::real (design/interfaces.md, décisions 61, 64 et 70 ; #108) : la lecture en double est
// l'arrondi correct de l'expression entière, comparée à l'arrondi correct d'un rationnel exact
// (+ − × ÷) et à la racine d'IEEE 754 ; encadrements, comparaisons à trois valeurs, indécidables
// (égalité, milieux, division par zéro), domaine, lectures concurrentes.
#include <wsl/numbers.hpp>

#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <thread>
#include <vector>

using wsl::integer;
using wsl::rational;
using wsl::real;
using namespace wsl::literals;

static_assert(wsl::number<real> && wsl::guarantee_v<real> == wsl::guarantee::exact && wsl::number_set_v<real> == wsl::number_set::reals);

namespace
{
    struct splitmix64
    {
        std::uint64_t s;
        std::uint64_t operator()()
        {
            std::uint64_t z = (s += 0x9e3779b97f4a7c15);
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9;
            z = (z ^ (z >> 27)) * 0x94d049bb133111eb;
            return z ^ (z >> 31);
        }
    };

    bool same(double a, double b) { return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b); }

    double random_double(splitmix64& g, int spread)
    {
        int const e = static_cast<int>(g() % static_cast<std::uint64_t>(2 * spread + 1)) - spread;
        return (g() & 1 ? -1 : 1) * std::ldexp(1 + static_cast<double>(g() >> 12) * 0x1p-52, e);
    }

    template <class F>
    bool throws_undecidable(F f)
    {
        try { f(); } catch (wsl::undecidable const&) { return true; }
        return false;
    }

    // v est-il exactement le milieu de deux doubles voisins ? (lecture alors indécidable)
    bool midpoint(rational const& v)
    {
        double const d = static_cast<double>(v);
        return v == (rational(d) + rational(std::nextafter(d, 1e300))) / 2
            || v == (rational(d) + rational(std::nextafter(d, -1e300))) / 2;
    }

    // La lecture de r est l'arrondi correct de v ; si v est un milieu, la lecture peut aussi être
    // indécidable (elle ne l'est pas quand le graphe est exact : somme ou produit de doubles).
    bool reads(real const& r, rational const& v)
    {
        try
        {
            return same(static_cast<double>(r), static_cast<double>(v));
        }
        catch (wsl::undecidable const&)
        {
            return midpoint(v);
        }
    }
}

int main()
{
    splitmix64 g{108};
    for (int i = 0; i < 1500; ++i)
    {
        double const x = random_double(g, 40), y = random_double(g, 40);
        rational const a(x), b(y);
        real const u(x), v(y);
        // + − × ÷ : l'arrondi correct de la valeur exacte (celle du rationnel).
        assert(reads(u + v, a + b) && reads(u * v, a * b) && reads(u / v, a / b));
        // Une expression entière : un seul arrondi, à la fin.
        rational const third(1, 3);
        real const e = (u + v) * real(third) - u / 7;
        assert(reads(e, (a + b) * third - a / 7));
        // √ : celle d'IEEE 754 (correctement arrondie).
        double const w = std::fabs(x);
        assert(same(static_cast<double>(sqrt(real(w))), std::sqrt(w)));
        // Comparaisons tranchées.
        assert((u < v).is_true() == (x < y) && (u < v).is_false() == (x >= y) && (u == v).is_true() == (x == y));
    }
    // Encadrements : largeur et contenu.
    real const two = 2, root2 = sqrt(two);
    auto const [lo, hi] = wsl::detail::reals::inspector::enclosure(root2, 300);
    assert(hi - lo <= rational(1, integer(2).pow(300)) && lo * lo < 2 && 2 < hi * hi);
    auto const [tl, th] = wsl::detail::reals::inspector::enclosure(real(rational(1, 10)), 80);
    assert(tl <= rational(1, 10) && rational(1, 10) <= th);
    // Valeurs exactes qui ne sont pas des milieux : tranchées.
    assert(static_cast<double>(root2 / sqrt(real(8))) == 0.5 && static_cast<double>(real(rational(1, 3)) * 3) == 1);
    assert(static_cast<double>(root2 * root2 - 2) == 0);
    // Indécidables : égalité de réels égaux, comparaison, division par zéro exact.
    assert((root2 * root2 == two).is_undecided() && (root2 * root2 < two).is_undecided());
    assert(throws_undecidable([&] { (void)static_cast<double>(1 / (root2 * root2 - 2)); }));
    assert(throws_undecidable([&] { (void)static_cast<bool>(root2 * root2 == two); }));
    // Constantes, mélanges exacts, domaine.
    assert(static_cast<double>(real(0.1_q)) == 0.1 && (root2 > 1.41_q).is_true() && (root2 * 2 + integer(1) > 3).is_true());
    bool domain = false;
    try { (void)static_cast<double>(sqrt(-two)); } catch (std::domain_error const&) { domain = true; }
    assert(domain);
    // Lectures concurrentes d'un même graphe : mêmes résultats (cache par niveau, sous verrou).
    real const shared = sqrt(real(3)) + sqrt(real(5)) / 7;
    std::vector<double> results(8);
    std::vector<std::thread> threads;
    for (std::size_t k = 0; k < results.size(); ++k)
        threads.emplace_back([&, k] { results[k] = static_cast<double>(shared * (k % 2 == 0 ? 1 : 1)); });
    for (auto& t : threads)
        t.join();
    for (double r : results)
        assert(same(r, results[0]) && same(r, std::sqrt(3.0) + std::sqrt(5.0) / 7) == same(r, results[0]));
    std::puts("numbers.real : OK");
}
