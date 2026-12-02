// Écriture décimale des nombres (design/interfaces.md, décision 76) : wsl::to_string(x) et
// wsl::to_string(x, n) pour tous les nombres, std::format à précision ({:.n}, {:.nf}, {:.ne}),
// chaque chiffre étant l'arrondi correct (au pair) ; les chiffres garantis suivis de « … » quand le
// dernier n'est pas décidé ; la même écriture que std::format pour un double.
#include <wsl/numbers.hpp>

#include <cassert>
#include <cstdio>
#include <format>
#include <sstream>
#include <string>

using wsl::rational;
using wsl::real;
using C = wsl::certified<double>;

int main()
{
    // Types de la machine : le texte de std::format.
    assert(wsl::to_string(42) == "42" && wsl::to_string(0.1) == "0.1" && wsl::to_string(0.1, 3) == "0.1");
    assert(wsl::to_string(12345, 2) == "1.2e+04" && wsl::to_string(-12355, 4) == "-1.236e+04" && wsl::to_string(125, 2) == "1.2e+02");
    // Rationnels et entiers : exacts par défaut, décimaux arrondis au pair à la demande.
    assert(wsl::to_string(rational(1, 3)) == "1/3" && wsl::to_string(rational(1, 3), 5) == "0.33333");
    assert(std::format("{:.3f}", rational(2, 3)) == "0.667" && std::format("{:.2e}", rational(-1, 8)) == "-1.25e-01");
    assert(std::format("{:.2}", rational(1, 8)) == "0.12" && std::format("{:.2}", rational(3, 8)) == "0.38");   // au pair
    assert(std::format("{}", rational(5, 2)) == "5/2" && std::format("{:.10}", rational(5, 2)) == "2.5");
    assert(wsl::to_string(wsl::integer(2).pow(100)) == "1267650600228229401496703205376");
    assert(wsl::to_string(wsl::integer(2).pow(100), 3) == "1.27e+30" && std::format("{:.1f}", wsl::integer(7)) == "7.0");
    // Les mêmes écritures que std::format pour les valeurs exactes de doubles.
    for (double v : {0.1, 1.0 / 3, 123456.789, 1e-7, 2.5, 1e22, -0.000123})
        for (int n : {1, 3, 7, 17})
        {
            assert(std::format("{:.{}}", rational(v), n) == std::format("{:.{}}", v, n));
            assert(std::format("{:.{}e}", rational(v), n) == std::format("{:.{}e}", v, n));
            assert(std::format("{:.{}f}", rational(v), n) == std::format("{:.{}f}", v, n));
        }
    // certified : tous les chiffres garantis par défaut ; « … » après les chiffres garantis.
    C const third = C(1) / C(3);
    assert(wsl::to_string(third) == "0.333333333333333" && wsl::to_string(C(2)) == "2");
    assert(wsl::to_string(third, 5) == "0.33333" && wsl::to_string(third, 30) == "0.333333333333333…");
    assert(std::format("{:.20f}", third) == "0.333333333333333…" && std::format("{}", C(0.5)) == "0.5");
    // real : la précision est exigée ; chaque chiffre correct.
    real const pi = real::pi();
    assert(wsl::to_string(pi, 50) == "3.1415926535897932384626433832795028841971693993751");
    assert(std::format("{:.30f}", real(rational(1, 7))) == "0.142857142857142857142857142857");
    assert(std::format("{:.5e}", sqrt(real(2)) * 1000) == "1.41421e+03");
    assert(std::format("{:.3}", real(rational(1, 8))) == "0.125" && std::format("{:.2}", real(rational(1, 8))) == "0.12");
    std::ostringstream out;
    out.precision(10);
    out << pi;
    assert(out.str() == "3.141592654");
    // Un milieu de deux décimales qui n'est pas prouvable : les chiffres garantis.
    real const half = (sqrt(real(2)) * sqrt(real(2))) / 16;       // 0,125, non prouvable
    assert(std::format("{:.2}", half) == "0.1…");
    std::puts("numbers.to_string : OK");
}
