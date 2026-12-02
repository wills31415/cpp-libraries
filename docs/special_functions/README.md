# `wsl::special_functions` (`sf`)

`#include <wsl/special_functions>` — fonctions spéciales en `float` et `double`,
reproductibles et `constexpr`, dans les deux modes comme
[`elementary_functions`](../elementary_functions/README.md).

| En-tête | Fonctions |
|---|---|
| `<wsl/special_functions/gamma>` | `tgamma`, `lgamma`, `digamma` |
| `<wsl/special_functions/error_functions>` | `erf`, `erfc`, `erf_inv`, `erfc_inv` |
| `<wsl/special_functions/incomplete_gamma>` | `gamma_p`, `gamma_q`, `gamma_p_inv`, `gamma_q_inv` |
| `<wsl/special_functions/incomplete_beta>` | `beta`, `lbeta`, `ibeta`, `ibetac`, `ibeta_inv`, `ibetac_inv` |
| `<wsl/special_functions/bessel>` | `cyl_bessel_i` |
| `<wsl/special_functions/numbers>` | `erf`, `erfc`, `erf_inv`, `lgamma`, `tgamma` sur `wsl::real` et `wsl::certified` |

```cpp
namespace sf = wsl::special_functions;
double g = sf::tgamma(4.5);
double q = sf::erfc(3.0);
double x = sf::gamma_p_inv(2.5, 0.15);
```

- Noms et conventions de `<cmath>` (C++17, fonctions spéciales mathématiques) quand ils
  existent ; ceux de la littérature sinon (`gamma_p`, `ibeta`).
- **Précision** mesurée près de 0,50 ulp (absolue près des zéros de `lgamma` et `digamma`) :
  [design/special.md](../../design/special.md), §6 à 8.
- Les fonctions élémentaires sont dans `ef`, pas ici : `ef::exp`, non `sf::exp`.

**Sur les nombres rigoureux** (#125) : `sf::erf`, `erfc`, `lgamma`, `tgamma` d'un `wsl::real`
sont des réels calculés en précision arbitraire (séries à reste majoré ; Stirling avec les nombres
de Bernoulli exacts, réflexion pour x < 0) : leur lecture est l'arrondi correct. Sur un
`wsl::integer` ou un `wsl::rational`, le résultat est un `wsl::real` (`sf::tgamma(wsl::rational(1, 2))`
est √π) ; sur un `wsl::certified`, un encadrement calculé par `wsl::real` sur tout l'encadrement
(inclure `<wsl/numbers/real>`). Pôles de Γ : `std::domain_error` sur un entier ≤ 0 exact,
`wsl::undecidable` s'il est peut-être atteint. Pas encore : `digamma`, inverses, fonctions
incomplètes, Bessel.

Exemple : [`examples/special_functions/gamma.cpp`](../../examples/special_functions/gamma.cpp).
