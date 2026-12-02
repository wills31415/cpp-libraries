// Constantes exactes et littéral _q (design/interfaces.md, décisions 70 et 75) : évaluation
// dans le type rencontré (double, float, entiers, rational), conversion implicite, expressions,
// code générique, arrondis corrects des littéraux comparés à ceux du compilateur, et à la
// compilation.
#include <wsl/numbers.hpp>

#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <format>
#include <numbers>

using namespace wsl::literals;
using wsl::rational;
using wsl::numbers::pi;

// Un littéral _q vaut, en double et en float, l'arrondi correct de sa valeur décimale : celui du
// compilateur pour le même littéral.
static_assert(double(0.1_q) == 0.1 && float(0.1_q) == 0.1f && double(2.5e-3_q) == 2.5e-3);
static_assert(double(1e23_q) == 1e23 && double(4.9406564584124654e-324_q) == 4.9406564584124654e-324);
static_assert(double(2.4703282292062328e-324_q) == 4.9406564584124654e-324);   // au-dessus du milieu
static_assert(double(1.7976931348623157e308_q) == 1.7976931348623157e308 && float(3.4028235e38_q) == 3.4028235e38f);
static_assert(double(123456789012345678901234567890.0_q) == 123456789012345678901234567890.0);
static_assert(double(0.30000000000000001665_q) == 0.30000000000000001665 && double(1'000.5_q) == 1000.5);
static_assert(double(0_q) == 0 && double(7_q) == 7 && int(3e2_q) == 300);
// Constantes : les arrondis corrects (ceux de <numbers>).
static_assert(double(pi) == 0x1.921fb54442d18p1 && double(wsl::numbers::e) == 0x1.5bf0a8b145769p1);
static_assert(wsl::numbers::pi_v<float> == std::numbers::pi_v<float>);
// Expressions de constantes et d'entiers, évaluées dans le type rencontré.
constexpr double tau = 2 * pi;
static_assert(tau == 2 * std::numbers::pi && double(pi / 2) == std::numbers::pi / 2);
static_assert(double(-0.5_q) == -0.5 && double(0.1_q * 3) == 0.1 * 3);

template <wsl::number T>
constexpr T affine(T x)
{
    return 2 * x + 0.1_q;
}
static_assert(affine(0.5) == 1.1 && affine(0.5f) == 2 * 0.5f + 0.1f);

int main()
{
    double const r = 1.5;
    assert(pi * r * r == std::numbers::pi * r * r && r + 0.1_q == r + 0.1 && 0.1_q < r);
    rational const q = 0.1_q;
    assert(q == rational(1, 10) && rational(0.1_q * 3) == rational(3, 10) && affine(rational(1, 2)) == rational(11, 10));
    assert(rational(1, 3) + 0.1_q == rational(13, 30) && 1.25e-2_q == rational(1, 80));
    assert(wsl::integer(2) * 3e3_q == 6000 && rational(12.5e-1_q) == rational(5, 4));
    assert(std::format("{}", 0.25_q) == "0.25" && std::format("{:.5f}", pi) == "3.14159");
    float const f = pi;
    assert(f == std::numbers::pi_v<float>);
    std::puts("numbers.constants : OK");
}
