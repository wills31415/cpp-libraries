// mdarray sur les nombres de la bibliothèque (design/interfaces.md, décisions 59 et 71 ; #110) :
// rationnels (contractions et sommes exactes), encadrements certifiés (certified, fonctions),
// réels calculables (une composition entière lue d'un seul arrondi), entiers sans borne.
#include <wsl/elementary_functions.hpp>
#include <wsl/mdarray.hpp>
#include <wsl/numbers.hpp>

#include <cassert>
#include <cmath>
#include <cstdio>

using Q = wsl::rational;
using R = wsl::real;
using I = wsl::certified<double>;
namespace ef = wsl::elementary_functions;

int main()
{
    auto [i, j] = wsl::axis<2>();
    // Rationnels : produit matrice-vecteur et sommes exacts.
    wsl::mdarray<Q, wsl::dims<2>> A(2, 2);
    wsl::mdarray<Q, wsl::dims<1>> x(2), y(2);
    A[0, 0] = Q(1, 2);
    A[0, 1] = Q(1, 3);
    A[1, 0] = 2;
    A[1, 1] = Q(-1, 7);
    x[0] = 3;
    x[1] = Q(1, 5);
    y[i] = A[i, j] * x[j];
    assert(y[0] == Q(47, 30) && y[1] == Q(209, 35) && sum(x) == Q(16, 5) && sum(x, wsl::exact) == Q(16, 5));
    wsl::mdarray<Q, wsl::dims<1>> z = x + x * 2 - Q(1, 3);
    assert(z[1] == Q(3, 5) - Q(1, 3) && prod(x) == Q(3, 5));
    // Entiers sans borne.
    wsl::mdarray<wsl::integer, wsl::dims<1>> n(3);
    n[0] = wsl::integer(2).pow(100);
    n[1] = -1;
    n[2] = wsl::integer(3).pow(50);
    assert(sum(n) == wsl::integer(2).pow(100) - 1 + wsl::integer(3).pow(50));
    // Intervalles : encadrements, fonctions élément par élément.
    wsl::mdarray<I, wsl::dims<1>> u(2);
    u[0] = 2;
    u[1] = I(Q(1, 3));
    wsl::mdarray<I, wsl::dims<1>> v = u * u + u;
    auto holds = [](I const& x, Q const& q) { return Q(x.lower()) <= q && q <= Q(x.upper()); };
    assert(double(v[0]) == 6 && holds(v[1], Q(4, 9)) && holds(sum(u), Q(7, 3)));
    wsl::mdarray<I, wsl::dims<1>> w = exp(u);
    assert(w[0].lower() < ef::exp(2.0, wsl::exact) && ef::exp(2.0, wsl::exact) < w[0].upper());
    // Réels : chaque élément est une expression entière, lue d'un seul arrondi.
    wsl::mdarray<R, wsl::dims<1>> r(3);
    r[0] = 1;
    r[1] = Q(1, 3);
    r[2] = 2;
    wsl::mdarray<R, wsl::dims<1>> e = exp(r);
    assert(static_cast<double>(e[0]) == ef::exp(1.0, wsl::exact) && static_cast<double>(e[2]) == ef::exp(2.0, wsl::exact));
    assert(static_cast<double>(sum(r)) == 10.0 / 3 && static_cast<double>(sum(r * r)) == static_cast<double>(Q(46, 9)));
    wsl::mdarray<R, wsl::dims<2>> M(2, 2);
    M[0, 0] = 1;
    M[0, 1] = Q(1, 3);
    M[1, 0] = 0;
    M[1, 1] = 3;
    wsl::mdarray<R, wsl::dims<1>> q(2), s(2);
    q[0] = 1;
    q[1] = Q(1, 3);
    s[i] = M[i, j] * q[j];
    assert(static_cast<double>(s[0]) == static_cast<double>(Q(10, 9)) && static_cast<double>(s[1]) == 1);
    std::puts("mdarray.numbers : OK");
}
