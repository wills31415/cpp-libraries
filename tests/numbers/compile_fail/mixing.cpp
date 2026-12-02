// Un flottant ne se mêle pas à un nombre exact (design/interfaces.md, décision 60) : 0.1 n'est
// pas 1/10. Les entiers machine, si ; une donnée flottante entre par une conversion écrite.
#include <wsl/numbers.hpp>

// ERREUR 1 : un flottant ne se mêle pas à un nombre exact
// ERREUR 2 : un flottant ne se mêle pas à un nombre exact
// ERREUR 3 : un flottant ne se mêle pas à un nombre exact
// ERREUR 4 : un flottant ne se mêle pas à un nombre exact
// ERREUR 5 : un flottant ne se mêle pas à un nombre exact
// ERREUR 6 : un flottant ne se mêle pas à un nombre exact

wsl::rational f(wsl::rational const& q, wsl::integer const& n)
{
#if CASE == 1
    return q + 0.1;
#elif CASE == 2
    return 0.5 * n;
#elif CASE == 3
    return q < 0.5 ? q : n;
#elif CASE == 4
    return n == 2.0 ? q : n;
#elif CASE == 5
    return (wsl::certified<double>(2) * 0.5).lower() > 0 ? q : n;
#elif CASE == 6
    return static_cast<double>(wsl::real(q) + 0.5) > 0 ? q : n;
#else
    (void)(wsl::certified<double>(2) * wsl::certified<double>(0.5) + 2);
    (void)(wsl::real(q) * wsl::real(0.5) + n);
    return q + 1 + n * 2 + wsl::rational(0.1) + n / 3;
#endif
}
