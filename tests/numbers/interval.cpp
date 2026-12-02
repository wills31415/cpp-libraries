// wsl::interval<T> (design/interfaces.md, décisions 61, 64, 74 et 75) : inclusion garantie
// (le résultat exact, calculé en rationnels, est toujours dans l'intervalle calculé), encadrement
// le plus serré (bornes arrondies vers l'extérieur d'un seul cran au plus), division par un
// intervalle qui contient 0, racine, intervalle vide, comparaisons à trois valeurs, entiers,
// constantes, et à la compilation.
#include <wsl/floating_point_arithmetic.hpp>
#include <wsl/numbers.hpp>

#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <format>
#include <limits>
#include <stdexcept>

using wsl::interval;
using wsl::rational;
namespace fpa = wsl::floating_point_arithmetic;
using namespace wsl::literals;

static_assert((interval(1.0, 3.0) + interval(2.0, 5.0)).identical(interval(3.0, 8.0)));
static_assert(intersection(interval(1.0, 3.0), interval(2.0, 5.0)).identical(interval(2.0, 3.0)));
static_assert(convex_hull(interval(1.0, 3.0), interval(2.0, 5.0)).identical(interval(1.0, 5.0)));
static_assert(intersection(interval(1.0, 2.0), interval(3.0, 4.0)).is_empty());
static_assert((interval(1.0, 3.0) < interval(2.0, 4.0)).is_undecided() && (interval(1.0, 2.0) < interval(3.0, 4.0)).is_true());
static_assert((interval(3, 4) * interval(-2, 5)).identical(interval(-8, 20)));                // ⟦a, b⟧, exact
static_assert(interval(1.0, 3.0).width() == 2 && interval(-3.0, 1.0).magnitude() == 3 && interval(-3.0, 1.0).mignitude() == 0);
static_assert(wsl::number<interval<double>> && wsl::guarantee_v<interval<double>> == wsl::guarantee::certified);
static_assert(wsl::guarantee_v<interval<int>> == wsl::guarantee::exact && wsl::number_set_v<interval<int>> == wsl::number_set::integers);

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

    double random_double(splitmix64& g)
    {
        int const e = static_cast<int>(g() % 120) - 60;
        return (g() & 1 ? -1 : 1) * std::ldexp(1 + static_cast<double>(g() >> 12) * 0x1p-52, e);
    }

    interval<double> random_interval(splitmix64& g)
    {
        double a = random_double(g), b = random_double(g);
        if (g() % 8 == 0)
            a = 0;
        if (b < a)
            std::swap(a, b);
        return {a, b};
    }

    // x est dans I, et I n'est pas plus large que l'arrondi vers l'extérieur de [lo, hi] exacts.
    bool tight(interval<double> const& I, rational const& lo, rational const& hi)
    {
        auto const down = interval<double>(lo).lower(), up = interval<double>(hi).upper();
        return I.lower() == down && I.upper() == up;
    }
}

int main()
{
    splitmix64 g{1788};
    for (int i = 0; i < 20000; ++i)
    {
        interval<double> const I = random_interval(g), J = random_interval(g);
        rational const a(I.lower()), b(I.upper()), c(J.lower()), d(J.upper());
        // Somme et produit : les bornes exactes sont des sommes et produits de bornes ; le résultat
        // calculé est leur encadrement le plus serré.
        assert(tight(I + J, a + c, b + d) && tight(I - J, a - d, b - c));
        rational const p[4] = {a * c, a * d, b * c, b * d};
        rational lo = p[0], hi = p[0];
        for (auto const& x : p)
        {
            lo = x < lo ? x : lo;
            hi = hi < x ? x : hi;
        }
        assert(tight(I * J, lo, hi));
        if (J.lower() > 0 || J.upper() < 0)
        {
            rational const q[4] = {a / c, a / d, b / c, b / d};
            rational ql = q[0], qh = q[0];
            for (auto const& x : q)
            {
                ql = x < ql ? x : ql;
                qh = qh < x ? x : qh;
            }
            assert(tight(I / J, ql, qh));
        }
        if (I.lower() >= 0)
        {
            auto const R = sqrt(I);
            assert(R.lower() * R.lower() <= I.lower() || fpa::multiply(R.lower(), R.lower(), fpa::toward_negative) <= I.lower());
            assert(rational(R.lower()) * rational(R.lower()) <= a && b <= rational(R.upper()) * rational(R.upper()));
            assert(R.lower() == fpa::sqrt(I.lower(), fpa::toward_negative) && R.upper() == fpa::sqrt(I.upper(), fpa::toward_positive));
        }
        // Comparaisons : tranchées seulement quand les intervalles sont séparés.
        auto const t = I < J;
        assert(t.is_true() == (I.upper() < J.lower()) && t.is_false() == (J.upper() <= I.lower()));
    }
    // Division par un intervalle qui contient 0 (IEEE 1788).
    double const inf = std::numeric_limits<double>::infinity();
    assert((interval(1.0, 2.0) / interval(0.0, 4.0)).identical(interval(0.25, inf)));
    assert((interval(1.0, 2.0) / interval(-4.0, 0.0)).identical(interval(-inf, -0.25)));
    assert((interval(-1.0, 2.0) / interval(0.0, 4.0)).is_entire() && (interval(1.0, 2.0) / interval(-1.0, 1.0)).is_entire());
    assert((interval(1.0, 2.0) / interval(0.0, 0.0)).is_empty() && sqrt(interval(-2.0, -1.0)).is_empty());
    assert(sqrt(interval(-1.0, 4.0)).identical(interval(0.0, 2.0)));
    assert((interval(0.0, 1.0) * interval(1.0, inf)).identical(interval(0.0, inf)));                // 0 × ∞ = 0
    // Constantes et littéraux : l'encadrement le plus serré de la valeur exacte.
    interval<double> const P = wsl::numbers::pi_v<interval<double>>;
    assert(P.lower() == 0x1.921fb54442d18p1 && P.upper() == 0x1.921fb54442d19p1);
    interval<float> const Pf = wsl::numbers::pi;
    assert(Pf.lower() == 0x1.921fb4p1f && Pf.upper() == 0x1.921fb6p1f);
    interval<double> const T = 0.1_q;
    assert(T.lower() == 0.09999999999999999 && T.upper() == 0.1 && T.width() == fpa::ulp(0.1) && T.lower() == fpa::predecessor(0.1));
    assert((interval(1.0, 2.0) * 0.5_q).identical(interval(0.5, 1.0)) && (2 * interval(1.0, 2.0)).identical(interval(2.0, 4.0)));
    // Vide, refus, entiers sans borne.
    auto const E = interval<double>::empty();
    assert(E.lower() == inf && (E + interval(1.0)).is_empty() && E.subset_of(interval(0.0, 1.0)));
    bool refused = false;
    try { (void)interval(3.0, 1.0); } catch (std::domain_error const&) { refused = true; }
    assert(refused);
    refused = false;
    try { (void)static_cast<bool>(interval(1.0, 3.0) < interval(2.0, 4.0)); } catch (wsl::undecidable const&) { refused = true; }
    assert(refused);
    interval<wsl::integer> const N(wsl::integer(2).pow(100), wsl::integer(2).pow(100) + 1);
    assert(((N - N).identical(interval<wsl::integer>(-1, 1))));
    assert(std::format("{}", interval(1.5, 2.0)) == "[1.5, 2]" && to_string(interval<double>::empty()) == "∅");
    std::puts("numbers.interval : OK");
}
