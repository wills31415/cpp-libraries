// wsl::certified<F> (design/interfaces.md, décisions 61, 64, 69 et 76) : inclusion garantie (le
// résultat exact, calculé en rationnels, est toujours dans l'encadrement calculé), encadrement le
// plus serré (bornes arrondies vers l'extérieur d'un seul cran au plus), domaines (domain_error
// dehors, undecidable à cheval), lecture (arrondi correct ou undecidable), comparaisons à trois
// valeurs, mélanges (entiers, rationnels, constantes, real), et à la compilation.
#include <wsl/floating_point_arithmetic.hpp>
#include <wsl/numbers.hpp>

#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <format>
#include <limits>
#include <stdexcept>

using C = wsl::certified<double>;
using wsl::rational;
namespace fpa = wsl::floating_point_arithmetic;
using namespace wsl::literals;

namespace
{
    constexpr C make(double a, double b) { return C(wsl::detail::numbers::from_bounds, a, b); }
    constexpr bool same(C const& x, C const& y) { return x.lower() == y.lower() && x.upper() == y.upper(); }

    template <class E, class Fn>
    bool throws(Fn f)
    {
        try { (void)f(); } catch (E const&) { return true; }
        return false;
    }
}

static_assert(same(make(1, 3) + make(2, 5), make(3, 8)) && same(C(2) * C(3), C(6)));
static_assert((make(1, 3) < make(2, 4)).is_undecided() && (make(1, 2) < make(3, 4)).is_true());
static_assert((C(2) == C(2)).is_true() && (make(1, 2) == make(1, 2)).is_undecided());
static_assert(same(abs(make(-3, 1)), make(0, 3)) && same(max(make(-1, 2), C(0)), make(0, 2)));
static_assert(wsl::number<C> && wsl::guarantee_v<C> == wsl::guarantee::certified && wsl::number_set_v<C> == wsl::number_set::reals);
static_assert(double(C(0.5)) == 0.5 && float(C(0.1)) == 0.1f);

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

    C random_certified(splitmix64& g)
    {
        double a = random_double(g), b = random_double(g);
        if (g() % 8 == 0)
            a = 0;
        if (b < a)
            std::swap(a, b);
        return make(a, b);
    }

    // L'encadrement calculé est l'arrondi vers l'extérieur de [lo, hi] exacts.
    bool tight(C const& x, rational const& lo, rational const& hi)
    {
        return x.lower() == C(lo).lower() && x.upper() == C(hi).upper();
    }
}

int main()
{
    splitmix64 g{1788};
    for (int i = 0; i < 20000; ++i)
    {
        C const x = random_certified(g), y = random_certified(g);
        rational const a(x.lower()), b(x.upper()), c(y.lower()), d(y.upper());
        assert(tight(x + y, a + c, b + d) && tight(x - y, a - d, b - c));
        rational const p[4] = {a * c, a * d, b * c, b * d};
        rational lo = p[0], hi = p[0];
        for (auto const& v : p)
        {
            lo = v < lo ? v : lo;
            hi = hi < v ? v : hi;
        }
        assert(tight(x * y, lo, hi));
        if (y.lower() > 0 || y.upper() < 0)
        {
            rational const q[4] = {a / c, a / d, b / c, b / d};
            rational ql = q[0], qh = q[0];
            for (auto const& v : q)
            {
                ql = v < ql ? v : ql;
                qh = qh < v ? v : qh;
            }
            assert(tight(x / y, ql, qh));
        }
        else
            assert(throws<wsl::undecidable>([&] { return x / y; }));
        if (x.lower() >= 0)
        {
            auto const r = sqrt(x);
            assert(r.lower() == fpa::sqrt(x.lower(), fpa::toward_negative) && r.upper() == fpa::sqrt(x.upper(), fpa::toward_positive));
        }
        auto const t = x < y;
        assert(t.is_true() == (x.upper() < y.lower()) && t.is_false() == (y.upper() <= x.lower()));
    }
    // Domaines (décision 76).
    assert(throws<std::domain_error>([] { return C(1) / C(0); }) && throws<wsl::undecidable>([] { return C(1) / make(-1, 1); }));
    assert(throws<std::domain_error>([] { return sqrt(make(-2, -1)); }) && throws<wsl::undecidable>([] { return sqrt(make(-1, 4)); }));
    assert(same(sqrt(max(make(-1e-17, 4), C(0))), make(0, 2)));
    double const inf = std::numeric_limits<double>::infinity();
    assert(same(make(0, 1) * make(1, inf), make(0, inf)));                                        // 0 × ∞ = 0
    // Lecture : arrondi correct, ou indécidable.
    assert(throws<wsl::undecidable>([] { return double(make(1, fpa::successor(1.0))); }));
    assert(float(make(1.5, fpa::successor(1.5))) == 1.5f && make(1, 3).midpoint() == 2 && make(1, 3).radius() == 1);
    // Entiers, rationnels, constantes : l'encadrement le plus serré.
    C const big(std::int64_t(1) << 53 | 1);
    assert(big.lower() == 0x1p53 && big.upper() == 0x1.0000000000001p53);
    C const P = wsl::numbers::pi_v<C>;
    assert(P.lower() == 0x1.921fb54442d18p1 && P.upper() == 0x1.921fb54442d19p1);
    wsl::certified<float> const Pf = wsl::numbers::pi;
    assert(Pf.lower() == 0x1.921fb4p1f && Pf.upper() == 0x1.921fb6p1f);
    C const T = 0.1_q;
    assert(T.lower() == fpa::predecessor(0.1) && T.upper() == 0.1);
    assert(same(make(1, 2) * 0.5_q, make(0.5, 1)) && same(2 * make(1, 2), make(2, 4)) && same(C(1) + rational(1, 2), C(1.5)));
    // real : l'encadrement le plus serré (un ulp), et le mélange certifié.
    wsl::real const s2 = sqrt(wsl::real(2));
    C const S(s2);
    assert(S.upper() == fpa::successor(S.lower()) && rational(S.lower()) * rational(S.lower()) < 2 && 2 < rational(S.upper()) * rational(S.upper()));
    assert((S * S).lower() <= 2 && 2 <= (S * S).upper());
    C const mixed = C(1) + s2;
    assert(mixed.lower() <= 1 + std::sqrt(2.0) && 1 + std::sqrt(2.0) <= mixed.upper() && fpa::successor(mixed.lower()) >= mixed.upper());
    assert(same(C(wsl::real(3)), C(3)));
    assert(std::format("{}", make(1.5, 2)) == "2" && std::format("{}", make(1.25, 2.75)) == "…" && wsl::to_string(C(2)) == "2");
    std::puts("numbers.certified : OK");
}
