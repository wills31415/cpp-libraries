// Une constante irrationnelle n'a pas de valeur exacte dans rational ; un littéral non entier,
// pas de valeur dans un type entier (design/interfaces.md, décision 70).
#include <wsl/numbers.hpp>

// ERREUR 1 : cette constante est irrationnelle
// ERREUR 2 : ce littéral n'est pas entier
// ERREUR 3 : ce littéral n'est pas entier
// ERREUR 4 : _q attend un littéral décimal

using namespace wsl::literals;

wsl::rational f(wsl::integer const& n)
{
#if CASE == 1
    return wsl::numbers::pi_v<wsl::rational>;
#elif CASE == 2
    return n * 0.5_q;
#elif CASE == 3
    return int(0.5_q);
#elif CASE == 4
    return 0x1p3_q;
#else
    return wsl::rational(n) * 5e-1_q + 2.5_q + n * 3e1_q;
#endif
}
