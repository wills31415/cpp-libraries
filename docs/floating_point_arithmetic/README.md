# `wsl::floating_point_arithmetic` (`fpa`)

La théorie des nombres flottants binaires, pour `float` (binary32) et `double` (binary64)
d'IEEE 754 (décision 66 de [design/interfaces.md](../../design/interfaces.md) ; référence :
Muller et al., *Handbook of Floating-Point Arithmetic*, 2018). Les autres bibliothèques s'en
servent en interne : on n'inclut `<wsl/floating_point_arithmetic>` que pour en nommer soi-même
les fonctions (analyse d'erreur, algorithmes compensés).

```cpp
namespace fpa = wsl::floating_point_arithmetic;
```

| Notion | Fonctions |
|---|---|
| Représentation | `fpa::exponent(x)` (2^e ≤ \|x\| < 2^(e+1)), `fpa::ulp(x)` (définition de Goldberg), `fpa::successor(x)`, `fpa::predecessor(x)` |
| Transformations exactes | `fpa::two_sum(a, b)`, `fpa::fast_two_sum(a, b)`, `fpa::two_product(a, b)` : `{rounded, error}`, dont la somme est exactement le résultat ; `fpa::unfused_mul(a, b)` : un produit jamais fusionné en fma |
| Arrondis dirigés | `fpa::add`, `subtract`, `multiply`, `divide`, `sqrt`, `fpa::round<float>(x)`, avec une direction : `fpa::to_nearest` (défaut), `toward_zero`, `toward_positive`, `toward_negative` |
| Sommes | `fpa::sum(range)`, `fpa::sum(range, direction)` : la somme exacte, arrondie une seule fois |

```cpp
auto [s, e] = fpa::two_sum(1e16, 1.0);                 // s + e = 1e16 + 1 exactement
fpa::add(1.0, 0x1p-60, fpa::toward_positive);          // 1 + 2⁻⁵²
fpa::sum(std::array{1e100, 1.0, -1e100});              // 1
```

**Arrondis dirigés sans le mode du processeur.** L'opération est calculée au plus proche ; le
signe de son erreur exacte (transformation exacte, ou accumulateur long près des sous-normaux)
dit de quel côté elle est tombée, et l'on passe au flottant voisin s'il le faut. Le résultat est
celui qu'IEEE 754 impose dans la direction demandée : mêmes bits partout, évaluable à la
compilation (sauf un débordement, que GCC refuse dans une évaluation constante), sans `fesetround` (lent, interdit en `constexpr`, mal respecté par les
compilateurs). Ce sera la base des intervalles (`wsl::interval`, #106).

**Domaines.** `two_sum` : sans débordement. `two_product` : produit fini et exposants de somme
≥ −969 (−101 en `float`), pour que l'erreur ne soit pas sous-normale ; avec ou sans fma
matérielle, mêmes bits. `fast_two_sum` : |a| ≥ |b|. `exponent` hors domaine : `INT_MIN` pour ±0,
`INT_MAX` pour ±∞ et NaN.

Restent internes (`fpa::detail`) : la virgule fixe multiprécision de Ziv, la représentation des
accumulateurs longs, les barrières. Conditions de la reproductibilité (types IEEE 754, pas de
`-ffast-math`, évaluation dans le type des opérandes, GCC ou Clang), vérifiées à la compilation :
[design/special.md](../../design/special.md), §2.3. Exemple :
[`examples/floating_point_arithmetic/enclosure.cpp`](../../examples/floating_point_arithmetic/enclosure.cpp).
