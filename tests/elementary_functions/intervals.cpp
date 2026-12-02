// Fonctions élémentaires sur les intervalles (design/interfaces.md, décisions 61 et 65 ; #107) :
// inclusion (l'arrondi correct de f(t), pour des points t de I — bornes, points tirés, voisins des
// extremums de sin et cos —, est dans f(I)), bornes à un ulp au plus de l'enveloppe des arrondis
// corrects, domaines (IEEE 1788), pôles de tan, intervalles float, et à la compilation.
#include <wsl/elementary_functions.hpp>
#include <wsl/numbers/interval.hpp>

#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>

namespace ef = wsl::elementary_functions;
namespace fpa = wsl::floating_point_arithmetic;
using wsl::interval;

static_assert(ef::exp(interval(0.0, 1.0)).contains(1.0) && ef::exp(interval(0.0, 1.0)).contains(0x1.5bf0a8b145769p1));
static_assert(ef::log(interval(-1.0, 1.0)).lower() == -std::numeric_limits<double>::infinity());
static_assert(ef::log(interval(-2.0, -1.0)).is_empty() && ef::sqrt(interval(-1.0, 4.0)).upper() == 2);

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

    double uniform(splitmix64& g, double a, double b) { return a + (b - a) * (static_cast<double>(g() >> 11) * 0x1p-53); }

    int failures = 0;
    void expect(bool ok, char const* what, double a, double b)
    {
        if (!ok && ++failures <= 20)
            std::printf("%s sur [%a, %a]\n", what, a, b);
    }

    // f(I) contient l'arrondi correct de f(t) aux bornes, à 64 points tirés, et aux points donnés.
    template <class F, class Fi>
    void check_inclusion(char const* name, interval<double> const& I, F f, Fi fi, std::initializer_list<double> extra = {})
    {
        auto const R = fi(I);
        auto inside = [&](double t) {
            if (!I.contains(t))
                return;
            double const v = f(t);
            if (v == v)
                expect(R.contains(v), name, I.lower(), I.upper());
        };
        inside(I.lower());
        inside(I.upper());
        splitmix64 g{std::bit_cast<std::uint64_t>(I.lower()) ^ 0x5eed};
        for (int k = 0; k < 64; ++k)
            inside(uniform(g, I.lower(), I.upper()));
        for (double t : extra)
            inside(t);
    }
}

int main()
{
    splitmix64 g{107};
    double const half_pi = 0x1.921fb54442d18p0;
    for (int i = 0; i < 3000; ++i)
    {
        double a = uniform(g, -50, 50), b = uniform(g, -50, 50);
        if (b < a)
            std::swap(a, b);
        if (i % 3 == 0)
            b = a + uniform(g, 0, 1e-3);                            // intervalles étroits
        interval<double> const I(a, b);
        check_inclusion("exp", I, [](double t) { return ef::exp(t, wsl::exact); }, [](auto const& x) { return ef::exp(x); });
        check_inclusion("expm1", I, [](double t) { return ef::expm1(t, wsl::exact); }, [](auto const& x) { return ef::expm1(x); });
        check_inclusion("exp2", I, [](double t) { return ef::exp2(t, wsl::exact); }, [](auto const& x) { return ef::exp2(x); });
        check_inclusion("atan", I, [](double t) { return ef::atan(t, wsl::exact); }, [](auto const& x) { return ef::atan(x); });
        check_inclusion("cbrt", I, [](double t) { return ef::cbrt(t, wsl::exact); }, [](auto const& x) { return ef::cbrt(x); });
        check_inclusion("log", I, [](double t) { return ef::log(t, wsl::exact); }, [](auto const& x) { return ef::log(x); });
        check_inclusion("log1p", I, [](double t) { return ef::log1p(t, wsl::exact); }, [](auto const& x) { return ef::log1p(x); });
        check_inclusion("sqrt", I, [](double t) { return ef::sqrt(t); }, [](auto const& x) { return ef::sqrt(x); });
        // sin et cos : les points voisins des sommets k π/2 (les doubles qui l'encadrent).
        double const k = std::floor(a / half_pi);
        std::initializer_list<double> near = {k * half_pi, std::nextafter((k + 1) * half_pi, 0.0), (k + 1) * half_pi,
                                              (k + 2) * half_pi, (k + 3) * half_pi, std::nextafter((k + 2) * half_pi, 1e9)};
        check_inclusion("sin", I, [](double t) { return ef::sin(t, wsl::exact); }, [](auto const& x) { return ef::sin(x); }, near);
        check_inclusion("cos", I, [](double t) { return ef::cos(t, wsl::exact); }, [](auto const& x) { return ef::cos(x); }, near);
        check_inclusion("tan", I, [](double t) { return ef::tan(t, wsl::exact); }, [](auto const& x) { return ef::tan(x); });
        interval<double> const J(uniform(g, -3, 3), 3.5);
        check_inclusion("hypot", I, [&](double t) { return ef::hypot(t, J.lower(), wsl::exact); }, [&](auto const& x) { return ef::hypot(x, J); });
        interval<double> const P(std::fabs(a) / 10, std::fabs(b) / 10 + std::fabs(a) / 10);
        check_inclusion("pow", P, [&](double t) { return ef::pow(t, J.upper(), wsl::exact); }, [&](auto const& x) { return ef::pow(x, J); });
        // Bornes : à un ulp au plus de l'enveloppe des arrondis corrects (fonctions croissantes).
        auto const E = ef::exp(I);
        expect(E.lower() == fpa::predecessor(ef::exp(a, wsl::exact)) && E.upper() == fpa::successor(ef::exp(b, wsl::exact)), "exp serré", a, b);
    }
    // Extremums, pôles, domaines.
    double const inf = std::numeric_limits<double>::infinity();
    assert(ef::sin(interval(0.0, 3.2)).upper() == 1 && ef::sin(interval(0.0, 3.2)).lower() < 0);
    assert(ef::cos(interval(-0.1, 0.1)).upper() == 1 && ef::cos(interval(3.0, 3.3)).lower() == -1);
    assert(ef::tan(interval(1.0, 2.0)).is_entire() && !ef::tan(interval(-1.0, 1.0)).is_entire());
    assert(ef::sin(interval(-inf, 0.0)).identical(interval(-1.0, 1.0)) && ef::exp(interval(-inf, 0.0)).lower() <= 0);
    assert(ef::log1p(interval(-1.0, 0.0)).lower() == -inf && ef::log1p(interval(-3.0, -1.0)).is_empty());
    assert(ef::pow(interval(0.0, 2.0), interval(-1.0, 1.0)).upper() == inf && ef::pow(interval(-2.0, -1.0), interval(1.0, 2.0)).is_empty());
    // Intervalles float.
    auto const Ef = ef::exp(interval(1.0f, 2.0f));
    assert(Ef.contains(ef::exp(1.0f, wsl::exact)) && Ef.contains(ef::exp(2.0f, wsl::exact)) && Ef.upper() < 7.4f);
    if (failures)
    {
        std::printf("elementary_functions.intervals : %d écarts\n", failures);
        return 1;
    }
    std::puts("elementary_functions.intervals : OK");
}
