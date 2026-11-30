# `wsl::measure_theory` (`meas`)

`#include <wsl/measure_theory>` — théorie de la mesure (décisions 39 et 53 à 55 de
[design/interfaces.md](../../design/interfaces.md)). L'algèbre des lois de `probability`
(produit, image, somme pondérée, convolution) y arrive par étapes (#21).

## Mesures

Une **mesure** (`meas::measure<M>`) a un espace de points (`value_type`) et une **mesure de
référence**, `meas::reference_measure(μ)`, par rapport à laquelle sa densité
`meas::density(μ, x)` est la dérivée de Radon–Nikodym dμ/dν. Tout le reste est une capacité,
détectée sur les membres : `meas::log_density`, `meas::total_mass`, le support.

**Domaines** (décision 56). `meas` ne contient que la théorie de la mesure. Une mesure peut
appartenir à un domaine plus riche (les lois : les probabilités) ; une construction dont toutes
les composantes partagent un domaine (produit, puissance tensorielle, image, convolution, mais
pas la somme pondérée, qui ne garde pas la masse 1) en reçoit les membres. Ainsi
`meas::product(N, E)` a `J(g)`, `J.cdf(x)`, `J.mean()` (écrits dans `probability`), et
`meas::product(N, meas::lebesgue)` seulement sa densité.

```cpp
namespace meas = wsl::measure_theory;
meas::reference_measure(laws::normal<float>{})    // meas::lebesgue_measure<float>
meas::reference_measure(laws::poisson<>{})        // meas::counting_measure<std::int64_t>
meas::reference_measure(laws::dirichlet<double, 3>{…})   // meas::simplex_measure<double, 3>
```

Une loi déduit sa référence de `pmf` (comptage) ou de `pdf` sur un réel (Lebesgue) ; sinon elle la
déclare (fonction membre `reference_measure()`) : une densité n'a de sens que par rapport à une
mesure dite.

## Mesures de référence (provisoires)

| Objet | Type | Mesure |
|---|---|---|
| `meas::lebesgue` | `lebesgue_measure<T>` | λ sur la droite réelle |
| — | `counting_measure<T>` | comptage (entiers, permutations, graphes…) |
| `meas::dirac(x)` | `dirac_measure<T>` | δₓ (sa propre référence ; ce n'est pas le comptage) |
| — | `orthogonal_group_haar_measure<V, N>`, `unitary_group_haar_measure<V, N>` | mesure de Haar normalisée de O(n), U(n) |
| `meas::sphere_surface<n>()`, `(n)` | `sphere_surface_measure<T, N>` | surface de Sⁿ⁻¹ |
| `meas::simplex<n>()`, `(n)` | `simplex_measure<T, N>` | λⁿ⁻¹ sur les n − 1 premières coordonnées du simplexe |
| — | `symmetric_matrices_measure<V, N>` | Π_{i<=j} dXᵢⱼ |
| — | `hermitian_matrices_measure<V, N>` | Π dXᵢᵢ Π_{i<j} d Re Xᵢⱼ d Im Xᵢⱼ |

La dimension est dans le type quand elle est fixée (rien n'est stocké, cohérence vérifiée à la
compilation), portée par l'objet sinon, comme `std::span`. Ces mesures sont **provisoires** :
à terme, la surface sera la mesure de Hausdorff restreinte à la sphère, le simplexe et les
matrices des images de Lebesgue par des cartes, sans changer les valeurs.

## Constructions

`meas::tensor_power<n>(μ)` (points `std::array`) et `meas::tensor_power(μ, n)` (points
`std::vector`) : μ^⊗n. λ³ s'écrit `meas::tensor_power<3>(meas::lebesgue)`.

```cpp
auto X = meas::tensor_power<3>(laws::normal<>{});   // trois normales indépendantes
X(g); X(g, wsl::exact); meas::density(X, {0.1, 0.2, 0.3}); X.mean();
```

Les capacités se propagent : densité (produit arrondi une fois), log-densité, répartition et
survie jointes, moments, entropie, support, tirage (n tirages dans l'ordre, exact si celui de μ
l'est). `meas::tensor_power<3>(meas::lebesgue)` n'a pas de tirage : l'appel ne compile pas.

`meas::pushforward(μ, f)` : la mesure image f#μ ; ses capacités viennent de ce que l'application
déclare.

```cpp
meas::pushforward(N, meas::affine({.scale = 3, .shift = -1}))   // laws::normal : famille fermée
meas::pushforward(T, meas::affine({.scale = -2, .shift = 5}))   // densité, répartition, quantiles, moments
meas::pushforward(N, meas::increasing(f, f_inverse, f_inverse_derivative))   // répartition, quantiles, densité
meas::pushforward(N, [](double x) { return x * x; })            // tirage seul
```

Une famille fermée le déclare par le membre `X.pushforward(f)`, qui rend une mesure (identité
toujours vraie : `a·N + b` est une normale) ou un `std::optional` (vraie sous condition :
changement d'échelle positif de l'exponentielle, de la gamma…) ; règle des opérateurs de la
bibliothèque standard (décision 56) : un objet principal et des paramètres, donc un membre. Référence (décision 56) : l'image f#ν de la référence ν de μ, simplifiée en Lebesgue (ou en comptage)
pour une image affine ou monotone quand ν en est un.

`meas::weighted_sum(meas::weighted(w₁, μ₁), …)` : la somme pondérée Σ wᵢ μᵢ (poids >= 0), de masse
Σ wᵢ μᵢ(E) ; densité, répartition et survie Σ wᵢ fᵢ quand les composantes ont la même référence
(sinon, Σ νᵢ à poids 1, sans densité : la référence de 0,5 λ + 0,5 δ₀ est λ + δ₀). Pas de tirage : normalisée par
`proba::normalize`, c'est un mélange (`proba::mixture`, de même type).

`meas::convolution(μ, ν)` : μ ∗ ν, l'image de μ ⊗ ν par la somme (pour des lois, la loi de X + Y,
X et Y indépendantes). Familles reconnues par la fonction amie cachée `convolution(X, Y)` (deux mesures pairs : règle des
opérateurs ; normale, Cauchy, Poisson, χ² ; sous condition : gamma, exponentielles, binomiales),
essayée dans les deux ordres ; sinon `convolution_measure` : cumulants,
convolution exacte des mesures discrètes (masse, répartition, quantile), tirage x + y.

## Contextes

Une mesure de `meas` qui est aussi une loi reçoit son domaine en paramètre (décision 56) :
`meas::dirac_measure<T>` est la mesure de Dirac, `meas::dirac_measure<T, proba::domain>`
(`proba::laws::dirac<T>`) la loi de Dirac, avec les membres d'une loi ; une seule définition, égales
et convertibles entre contextes, la référence étant la mesure. De même, les mesures de Haar
normalisées de O(n) et U(n) sont, lues dans le contexte des probabilités, les lois uniformes
`laws::uniform_orthogonal_group` et `laws::uniform_unitary_group`.
