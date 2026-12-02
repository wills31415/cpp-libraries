# `wsl::probability` (`proba`)

`#include <wsl/probability>` — les lois de probabilité comme **objets mathématiques** :
paramètres nommés, opérations en membres ; seules les variables se tirent (`proba::variable X{N}; X(g)`, décision 72).

```cpp
namespace proba = wsl::probability;
proba::laws::normal const N({.mean = 1.0, .stddev = 2.0});
N.cdf(3.0); N.quantile(0.975); N.pdf(0.5); N.mean(); N.variance();
proba::variable X{N};             // une loi ne se tire pas : une variable de loi N
double x = X(g);                  // tirage approché (le défaut : ziggourat)
double y = X(g, wsl::exact);      // tirage exact
std::vector<double> v = N(1000, g);
```

## Lois (`proba::laws`)

- **Continues** : `uniform`, `exponential`, `normal`, `gamma`, `beta`, `chi_squared`,
  `student_t`, `lognormal`, `cauchy`, `fisher_f`, `weibull`, `laplace`, `logistic`, `pareto`,
  `gumbel`, `frechet`, `rayleigh`, `triangular`, `arcsine`, `erlang`, `inverse_gaussian`,
  `rice`, `skew_normal`, `stable`.
- **Discrètes** : `discrete_uniform`, `bernoulli`, `geometric`, `poisson`, `binomial`,
  `negative_binomial`, `hypergeometric`, `beta_binomial`, `logarithmic`,
  `discrete_gaussian`, `skellam`, `zipf`, `categorical`.
- **Multivariées** : `dirichlet`, `multinomial`, `multivariate_normal`,
  `multivariate_student_t`, `wishart`, `inverse_wishart`, `uniform_sphere`, `uniform_ball`,
  `von_mises`, `von_mises_fisher` (dimension fixe ou dynamique).
- **Combinatoires** (tirage exact) : permutations (`uniform_permutation`, `ewens`,
  `mallows`), parties et mots, partitions, compositions, graphes (`erdos_renyi`,
  `barabasi_albert`, `random_regular_graph`…), arbres ; matrices aléatoires
  (`uniform_orthogonal_group`, `uniform_unitary_group`, `goe`, `gue`).

Moments, densité ou masse, répartition, survie, quantile et quantile de survie : erreur
mesurée sous 0,51 ulp, contre des références mpmath.

## Tirages et modes

`X(g)`, X une variable, prend la variante approchée de sa loi si elle en a une, son seul tirage sinon ;
`X(g, wsl::exact)` demande le tirage exact (arrondi correct d'un tirage réel exact, nombre de
bits consommés fixé), **refusé à la compilation** pour une loi qui n'en a pas
(`L::sampling` le dit). Reproductibilité (décision 51) : à build égal, mêmes tirages et mêmes
valeurs ; d'une plateforme à l'autre, les tirages **exacts** restent identiques au bit près
(nombre de mots consommés compris), les tirages approchés et les fonctions des lois peuvent
différer d'un arrondi (une décision de rejet peut alors basculer et décaler la suite).

**Opérations** (décision 57) : chaque opération d'une loi (`pdf`, `cdf`, `quantile`, moments,
entropie…) est approchée sans étiquette et prend `wsl::exact` quand elle a une version exacte
(`N.support(wsl::exact)`). Une opération sans version exacte refuse `wsl::exact` par une
contrainte (détectable : `requires { N.cdf(x, wsl::exact); }` est faux). Exactes
aujourd'hui : les supports, la loi de Dirac, la moyenne et le support des lois uniformes sur
O(n), et les moments rationnels de l'exponentielle, de la gamma, des uniformes, de la binomiale,
de la géométrique, de la bêta, de la χ²… (calculés en rationnels exacts, arrondis une fois) ; les
répartitions exactes viendront loi par loi.

**Lois rigoureuses** (décisions 67 et 77 ; #109) : le premier argument d'une loi, `RealType`, est
le corps de ses nombres réels, puis `IntType` pour ses valeurs entières. En `wsl::rational` ou
`wsl::real` (pour l'instant `uniform`, `discrete_uniform`, `bernoulli`, `binomial`, `geometric`,
`exponential`, `normal`), chaque fonction suit sa formule, résultat par clôture :

```cpp
laws::binomial<wsl::rational> B({.trials = 10, .p = wsl::rational(1, 3)});
B.pmf(3);                      // rationnel exact : 15360/59049
B.quantile(wsl::rational(1, 2));   // 3, décidé dans ℚ
laws::normal<wsl::rational> N({.mean = 1, .stddev = wsl::rational(1, 2)});
N.cdf(wsl::rational(2));       // wsl::real : (1/2) erfc(−√2), lu d'un seul arrondi
N.quantile(wsl::rational(39, 40));  // wsl::real, autant de chiffres qu'on veut
```

Hors du domaine (quantile en 0 ou 1, log-densité hors du support) : `std::domain_error`. Une
variable d'une loi rigoureuse se lit en `wsl::real` exact (décision 79) : `proba::variable
X{laws::exponential<wsl::rational>({.rate = 2})}; wsl::real x = X(g);`. En `double`,
`Z(g, wsl::exact)` est l'arrondi correct du réel exact de toute expression (`X * Y`, `exp(X)`…).

**Supports** (décision 76) : `X.support()` est un [`wsl::sets::interval`](../sets/README.md) :
`exponential` donne [0, +∞[ (le côté infini est ouvert), `bernoulli` {faux, vrai} en
`sets::interval<bool>`, les lois matricielles un pavé de matrices dans l'ordre produit. Bornes :
`S.lower()`, `S.upper()` (±∞ pour un côté non borné), `S.contains(x)`.

## Algèbre des lois et variables aléatoires

Aux noms de la théorie de la mesure : `truncate`, `normalize` (mesure finie divisée par sa masse) et `mixture`,
défini comme `normalize ∘ meas::weighted_sum` : `proba::mixture(meas::weighted(0.3, N),
meas::weighted(0.7, G))`. L'image d'une loi, la loi jointe de lois indépendantes
et la loi d'une somme indépendante sont des constructions de `meas`, valables pour toutes les mesures
([measure_theory](../measure_theory/README.md)) : `meas::pushforward(N, meas::affine({.scale = 3,
.shift = -1}))` (une normale : les familles fermées le déclarent par le membre
`X.pushforward(f)`), `meas::pushforward(N, meas::increasing(f, f⁻¹,
(f⁻¹)'))`, `meas::product(N, E)`, `meas::tensor_power<3>(N)`, `meas::convolution(P, Q)` (qui reconnaît les
familles par la fonction amie cachée `convolution(P, Q)` des lois : Poisson + Poisson = Poisson).
Variables aléatoires sur un espace probabilisé commun : `proba::variable X{law}`, expressions
`2 * X + Y` évaluées paresseusement, une issue `auto w = proba::outcome(g);` puis `X(w)`, `Z(w)`,
`proba::evaluate(w, X, Z)` sur le même ω (chaque variable de base tire dans son propre flux :
l'ordre des lectures ne compte pas ; `Z(g)` est une issue nouvelle ; `Z()` aussi, sur le générateur
du fil courant, `wsl::random::seed(n)` pour le réensemencer), espérance et covariance par
linéarité ([design/variables.md](../../design/variables.md)).

Sous-domaine : [processus stochastiques](stochastic_processes/README.md). Conception :
[design/random.md](../../design/random.md). Exemple :
[`examples/probability/laws.cpp`](../../examples/probability/laws.cpp).
