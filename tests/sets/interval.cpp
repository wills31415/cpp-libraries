// wsl::sets::interval<T> (design/interfaces.md, décision 76) : bornes ouvertes et infinies, ouverture
// normalisée dans ℤ et {faux, vrai}, vide, appartenance, inclusion, égalité ensembliste,
// intersection, enveloppe convexe, images (somme, affine, monotone), affichage, et à la compilation.
#include <wsl/sets.hpp>

#include <cassert>
#include <cmath>
#include <cstdio>
#include <format>
#include <limits>
#include <stdexcept>

namespace sets = wsl::sets;
using sets::open;
using D = sets::interval<double>;
using Z = sets::interval<int>;
using wsl::infinity;

static_assert(D(0, 1).contains(0) && !D(open(0), 1).contains(0) && D(open(0), 1).contains(1));
static_assert(Z(open(0), 3) == Z(1, 3) && Z(0, open(3)) == Z(0, 2) && Z(open(0), open(1)).is_empty());
static_assert(D(3, 1).is_empty() && D(open(1), 1).is_empty() && D(1, 1).contains(1));
static_assert(D(0, infinity).upper_is_open() && !D(0, infinity).bounded_above() && D(0, infinity).contains(1e300));
static_assert(sets::interval<bool>(open(false), true) == sets::interval<bool>(true, true));
static_assert(sets::interval<bool>(false, true).contains(false) && sets::interval<bool>(false, true).contains(true));

int main()
{
    double const inf = std::numeric_limits<double>::infinity();
    // Bornes infinies : ouvertes ; ±∞ de double et wsl::infinity au même sens.
    assert(D(0, inf) == D(0, infinity) && D(-infinity, infinity) == D::entire() && D::entire().lower() == -inf);
    bool refused = false;
    try { (void)D(infinity, 0); } catch (std::domain_error const&) { refused = true; }
    assert(refused);
    refused = false;
    try { (void)Z(0, infinity).upper(); } catch (std::domain_error const&) { refused = true; }
    assert(refused && Z(0, infinity).contains(1 << 30));
    // Inclusion, égalité, intersection, enveloppe.
    assert(D(open(0), 1).subset_of(D(0, 1)) && !D(0, 1).subset_of(D(open(0), 1)) && D::empty().subset_of(D(5, 6)));
    assert(intersection(D(0, 2), D(open(1), 3)) == D(open(1), 2) && intersection(D(0, 1), D(2, 3)).is_empty());
    assert(intersection(D(0, open(1)), D(1, 2)).is_empty());
    assert(convex_hull(D(0, open(1)), D(open(2), 3)) == D(0, 3) && convex_hull(D::empty(), D(1, 2)) == D(1, 2));
    assert(convex_hull(D(0, open(1)), D(open(0), 1)) == D(0, 1));
    // Images : somme, affine, monotone.
    assert(D(0, infinity) + D(0, infinity) == D(0, infinity) && D(0, 1) + D(open(1), 2) == D(open(1), 3));
    assert(2.0 * D(0, 1) + 1.0 == D(1, 3) && -D(0, infinity) == D(-infinity, 0) && -2.0 * D(open(0), 1) == D(-2, open(0)));
    D const S = D(0, 1) + D(0, 0x1p-60);
    assert(S.lower() == 0 && S.upper() == std::nextafter(1.0, 2.0));                            // vers l'extérieur
    auto const ex = [](double x) { return std::exp(x); };
    assert(increasing_image(D::entire(), ex) == D(open(0), infinity));                           // exp(ℝ) = ]0, +∞[
    assert(increasing_image(D(-infinity, 0), ex) == D(open(0), 1));
    assert(decreasing_image(D(1, infinity), [](double x) { return 1 / x; }) == D(open(0), 1));
    assert(Z(0, 3) + Z(0, 3) == Z(0, 6) && 2 * Z(1, 2) == Z(2, 4));
    // Affichage.
    assert(to_string(D(open(0), infinity)) == "]0, +∞[" && std::format("{}", Z(open(0), 3)) == "[1, 3]");
    assert(to_string(D::empty()) == "∅" && to_string(sets::interval<bool>(false, true)) == "[false, true]");
    std::puts("sets.interval : OK");
}
