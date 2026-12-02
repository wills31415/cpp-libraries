// Délai : 600
// Fonctions élémentaires sur wsl::real (#108) : la lecture en double de f(real(x)) est l'arrondi
// correct de f(x), comparé à ef::f(x, wsl::exact) (arrondi correct prouvé, calculé par un tout
// autre algorithme) ; constantes ; compositions exactes (exp(log 7) = 7) ; domaine ; ef::f(real).
#include <wsl/elementary_functions.hpp>
#include <wsl/numbers.hpp>

#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <stdexcept>

namespace ef = wsl::elementary_functions;
using wsl::real;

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
    bool same(double a, double b) { return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b); }

    int failures = 0;
    void expect(bool ok, char const* name, double x, double got, double want)
    {
        if (!ok && ++failures <= 20)
            std::printf("%s(%a) : %a, attendu %a\n", name, x, got, want);
    }

    template <class Real, class Exact>
    void compare(char const* name, double x, Real fr, Exact fe)
    {
        double const got = static_cast<double>(fr(real(x))), want = fe(x);
        expect(same(got, want) || (got == 0 && want == 0), name, x, got, want);
    }
}

int main()
{
    splitmix64 g{2108};
    for (int i = 0; i < 60; ++i)
    {
        double const x = uniform(g, -30, 30), y = uniform(g, 1e-3, 50), small = uniform(g, -1, 1) * std::ldexp(1.0, -static_cast<int>(g() % 40));
        compare("exp", x, [](real const& v) { return exp(v); }, [](double v) { return ef::exp(v, wsl::exact); });
        compare("expm1", small, [](real const& v) { return expm1(v); }, [](double v) { return ef::expm1(v, wsl::exact); });
        compare("exp2", x, [](real const& v) { return exp2(v); }, [](double v) { return ef::exp2(v, wsl::exact); });
        compare("log", y, [](real const& v) { return log(v); }, [](double v) { return ef::log(v, wsl::exact); });
        compare("log2", y, [](real const& v) { return log2(v); }, [](double v) { return ef::log2(v, wsl::exact); });
        compare("log10", y, [](real const& v) { return log10(v); }, [](double v) { return ef::log10(v, wsl::exact); });
        compare("log1p", small, [](real const& v) { return log1p(v); }, [](double v) { return ef::log1p(v, wsl::exact); });
        compare("sin", x, [](real const& v) { return sin(v); }, [](double v) { return ef::sin(v, wsl::exact); });
        compare("cos", x, [](real const& v) { return cos(v); }, [](double v) { return ef::cos(v, wsl::exact); });
        compare("tan", x, [](real const& v) { return tan(v); }, [](double v) { return ef::tan(v, wsl::exact); });
        compare("atan", x, [](real const& v) { return atan(v); }, [](double v) { return ef::atan(v, wsl::exact); });
        compare("cbrt", x, [](real const& v) { return cbrt(v); }, [](double v) { return ef::cbrt(v, wsl::exact); });
        compare("pow", y, [&](real const& v) { return pow(v, real(x / 10)); }, [&](double v) { return ef::pow(v, x / 10, wsl::exact); });
        compare("hypot", x, [&](real const& v) { return hypot(v, real(y)); }, [&](double v) { return ef::hypot(v, y, wsl::exact); });
        // ef::f sur un real : le même réel.
        assert(same(static_cast<double>(ef::exp(real(x))), ef::exp(x, wsl::exact)));
    }
    // Grands arguments : réduction par π/2 et ln 2 à haute précision.
    for (double x : {1e10, -3e15, 1e300 * 0 + 12345.678, 700.0, -740.0})
    {
        compare("sin", x, [](real const& v) { return sin(v); }, [](double v) { return ef::sin(v, wsl::exact); });
        compare("exp", x, [](real const& v) { return exp(v); }, [](double v) { return ef::exp(v, wsl::exact); });
    }
    // Sur un nombre exact : un réel (ℚ n'est pas clos par exp, √…).
    auto const half = ef::exp(wsl::rational(1, 2));
    static_assert(std::is_same_v<decltype(half), real const>);
    assert(same(static_cast<double>(half), ef::exp(0.5, wsl::exact)) && static_cast<double>(ef::sqrt(wsl::rational(4))) == 2);
    assert(same(static_cast<double>(ef::log(wsl::integer(10))), ef::log(10.0, wsl::exact)));
    // Constantes, compositions exactes, domaine.
    assert(static_cast<double>(wsl::numbers::pi_v<real>) == std::numbers::pi && static_cast<double>(real::ln2()) == std::numbers::ln2);
    assert(static_cast<double>(wsl::numbers::e_v<real>) == std::numbers::e && static_cast<double>(wsl::numbers::phi_v<real>) == std::numbers::phi);
    assert(static_cast<double>(wsl::numbers::inv_sqrtpi_v<real>) == std::numbers::inv_sqrtpi);
    assert(static_cast<double>(exp(log(real(7)))) == 7 && static_cast<double>(sin(wsl::numbers::pi_v<real>)) == 0);
    real const pi = wsl::numbers::pi;
    assert(static_cast<float>(pi) == std::numbers::pi_v<float> && (sin(pi) == 0).is_undecided());
    bool domain = false;
    try { (void)static_cast<double>(log(real(-1))); } catch (std::domain_error const&) { domain = true; }
    assert(domain);
    if (failures)
    {
        std::printf("numbers.real.functions : %d écarts\n", failures);
        return 1;
    }
    std::puts("numbers.real.functions : OK");
}
