// Fonctions spéciales et atan2 sur wsl::real, γ d'Euler (#125) : la lecture est l'arrondi correct
// (références mpmath à 300 bits, relevées une fois), chiffres en précision arbitraire, pôles de Γ,
// coupure d'atan2, et les mêmes fonctions sur wsl::certified et wsl::rational.
// Délai : 300
#include <wsl/elementary_functions.hpp>
#include <wsl/numbers.hpp>
#include <wsl/special_functions.hpp>

#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <format>
#include <stdexcept>
#include <string>

namespace ef = wsl::elementary_functions;
namespace sf = wsl::special_functions;
using wsl::rational;
using wsl::real;
using C = wsl::certified<double>;

namespace
{
    template <class E, class Fn>
    bool throws(Fn f)
    {
        try { (void)f(); } catch (E const&) { return true; }
        return false;
    }
    bool holds(C const& x, double v) { return x.lower() <= v && v <= x.upper(); }
}

int main()
{
    // erf, erfc : arrondis corrects.
    struct case1 { double x, erf, erfc; };
    for (auto const& c : {case1{0.1, 0x1.cca5ea24fb334p-4, 0x1.c66b42bb60999p-1}, case1{0.5, 0x1.0a7ef5c18edd2p-1, 0x1.eb02147ce245cp-2},
                          case1{1, 0x1.af767a741088bp-1, 0x1.4226162fbddd5p-3}, case1{2.5, 0x1.ffcaa8f4c9beap-1, 0x1.aab859b20ac9ep-12},
                          case1{5, 0x1.fffffffffc9e8p-1, 0x1.b0c1a759f7739p-40}, case1{-0.3, -0x1.50838881dea0fp-2, 0x1.5420e22077a84p+0},
                          case1{6, 1, 0x1.8cf81557d20b6p-56}, case1{27, 1, 0x0.0000000019e0fp-1022}, case1{-4, -0x1.ffffff7b91176p-1, 0x1.ffffffbdc88bbp+0}})
    {
        assert(double(erf(real(c.x))) == c.erf && double(erfc(real(c.x))) == c.erfc);
        assert(holds(sf::erf(C(c.x)), c.erf) && holds(sf::erfc(C(c.x)), c.erfc));
    }
    assert(double(erfc(real(1000))) == 0);
    // lgamma, tgamma : arrondis corrects ; réflexion pour x < 0.
    struct case2 { double x, lgamma, tgamma; };
    for (auto const& c : {case2{0.5, 0x1.250d048e7a1bdp-1, 0x1.c5bf891b4ef6bp+0}, case2{1.5, -0x1.eeb95b094c191p-4, 0x1.c5bf891b4ef6bp-1},
                          case2{3, 0x1.62e42fefa39efp-1, 2}, case2{10.5, 0x1.be199a0f64394p+3, 0x1.14ade639225cap+20},
                          case2{100.25, 0x1.6848d8e681f58p+8, 0x1.b7d035f47bc48p+519}, case2{-0.5, 0x1.43f89a3f0edd6p+0, -0x1.c5bf891b4ef6bp+1},
                          case2{-2.5, -0x1.ccbf9f5ed0f16p-5, -0x1.e3ff812e32183p-1}, case2{1e-5, 0x1.7069d68f4ec83p+3, 0x1.869f6c3c3e0bbp+16},
                          case2{170.5, 0x1.6000911686cd6p+9, 0x1.9589f849167a8p+1015}})
    {
        assert(double(lgamma(real(c.x))) == c.lgamma && double(tgamma(real(c.x))) == c.tgamma);
        assert(holds(sf::lgamma(C(c.x)), c.lgamma) && holds(sf::tgamma(C(c.x)), c.tgamma));
    }
    assert(double(sf::tgamma(rational(5))) == 24 && double(sf::tgamma(rational(1, 2)) * sf::tgamma(rational(1, 2))) == double(real::pi()));
    // erf⁻¹ : arrondis corrects ; |x| ≥ 1 hors du domaine.
    assert(double(erf_inv(real(0.5))) == 0x1.e861fbb24c00ap-2 && double(erf_inv(real(-0.9))) == -0x1.29c0146770651p+0);
    assert(double(erf_inv(real(0x1.fffffffffe000p-1))) == 0x1.4347bf36fbae8p+2 && double(erf_inv(real(1e-10))) == 0x1.85c4480205e36p-34);
    assert(double(erf_inv(real(0))) == 0 && throws<std::domain_error>([] { return double(erf_inv(real(1))); }));
    assert(holds(sf::erf_inv(C(0.5)), 0x1.e861fbb24c00ap-2));
    // Pôles : exacts, std::domain_error ; encadrés, indécidables.
    assert(throws<std::domain_error>([] { return double(tgamma(real(-2))); }) && throws<std::domain_error>([] { return double(lgamma(real(0))); }));
    C const third = C(1) / C(3);
    assert(throws<wsl::undecidable>([&] { return sf::tgamma(C(-1) + (third - third)); }));
    assert(throws<std::domain_error>([] { return sf::tgamma(C(-3)); }));
    // atan2 : quadrants, coupure, origine.
    assert(double(atan2(real(1), real(-1))) == 0x1.2d97c7f3321d2p+1 && double(atan2(real(-3), real(-1))) == -0x1.e47df3d0dd4d1p+0);
    assert(double(ef::atan2(real(2), real(0.5))) == 0x1.5368c951e9cfdp+0 && double(atan2(real(0), real(-2))) == double(real::pi()));
    assert(throws<std::domain_error>([] { return double(atan2(real(0), real(0))); }));
    assert(holds(ef::atan2(C(1), C(-1)), 0x1.2d97c7f3321d2p+1) && holds(ef::atan2(C(0), C(-2)), 0x1.921fb54442d18p+1));
    assert(throws<wsl::undecidable>([&] { return ef::atan2(third - third, C(-1)); }));
    assert(throws<std::domain_error>([] { return ef::atan2(C(0), C(0)); }));
    // Balayage : la lecture est à quelques ulps de l'approché de sf (bornes mesurées de sf).
    std::uint64_t state = 125;
    auto next = [&] {
        state = state * 6364136223846793005u + 1442695040888963407u;
        return static_cast<double>(state >> 11) * 0x1p-53;
    };
    auto close = [](double a, double b) { return a == b || std::fabs(a - b) <= 4 * std::fabs(b) * 0x1p-52; };
    for (int i = 0; i < 60; ++i)
    {
        double const x = (next() - 0.5) * 12, y = 0.01 + next() * 60, z = -10 + next() * 9.9;
        assert(close(double(erf(real(x))), sf::erf(x)) && close(double(erfc(real(x))), sf::erfc(x)));
        assert(close(double(lgamma(real(y))), sf::lgamma(y)) && close(double(tgamma(real(y))), sf::tgamma(y)));
        if (std::fabs(z - std::nearbyint(z)) > 1e-3)
            assert(close(double(lgamma(real(z))), sf::lgamma(z)) && close(double(tgamma(real(z))), sf::tgamma(z)));
    }
    // Précision arbitraire : γ d'Euler, erf(1), Γ(1/3).
    assert(wsl::to_string(real::egamma(), 50) == "0.57721566490153286060651209008240243104215933593992");
    assert(wsl::to_string(wsl::numbers::egamma_v<real>, 20) == "0.57721566490153286061");
    assert(wsl::to_string(erf(real(1)), 50) == "0.8427007929497148693412206350826092592960669979663");
    assert(wsl::to_string(tgamma(real(rational(1, 3))), 40) == "2.678938534707747633655692940974677644129");
    std::puts("numbers.real.special : OK");
}
