# Journal des versions

Numérotation `MAJEUR.MINEUR.CORRECTIF`. Tant que `MAJEUR` vaut 0, une version
mineure peut casser l'interface ; un correctif, jamais. Chaque entrée est rangée
par bibliothèque, pour savoir quoi vérifier en montant de version dans un projet.

## [Non publié]

### ci
- Interne : `tools/ci/incident.sh` note un incident aussitôt dans un journal local
  (`design/ci-incidents.pending.md`, ignoré par git), sans commit ni PR ; `--fold` le verse dans
  `design/ci-incidents.md` ; `tools/check.sh` n'enregistre pas l'état vérifié tant que des entrées
  attendent.

### probability
- Nouveauté : les processus à marcheur sont des variables (décision 81 ; #111) : marches
  aléatoires, chaînes de Markov, urne de Pólya, restaurant chinois, Poisson, chaîne de Markov en
  temps continu ; brownien géométrique, pont brownien (exacts aux instants dyadiques),
  Ornstein–Uhlenbeck (approché). `proba::variable X{P}; X(w)` est la trajectoire de l'issue : `X(w)[k]` (l'état
  d'indice k, fonction de ω et de k seuls, lisible dans tout ordre), `count(t)` (comptage),
  `at_time(t)` (processus à sauts), en convention càdlàg.
- Rupture : `trajectory(P, g)` devient interne (`proba::detail::trajectory`).

### probability
- Nouveauté : le mouvement brownien comme variable (décisions 73 et 80 ; #111, étape 5).
  `proba::variable B{processes::brownian_motion({…})}` ; `B(w)` la trajectoire de l'issue
  (`brownian_path`, construction de Lévy : lisible en tout instant, dans tout ordre ;
  `path.exact(t)` réel exact pour tout instant double) ; `B.at(t)` la variable réelle B_t (même flux,
  même identité pour le même t), dans l'algèbre des variables, E, Var, Cov par la structure
  (Cov(B_s, B_t) = σ² min(s, t)), exacte en `wsl::exact`. Les variables ont une identité de flux
  (`stream_id`) distincte de leur identité de valeur.

### probability, numbers
- Nouveauté : le mode exact des variables passe par le réel exact (décision 79 ; #111, étape 4).
  `Z(w, wsl::exact)` est l'arrondi correct du réel exact de Z pour **toute** expression dont les
  feuilles ont un tirage réel (paresseux : normale, exponentielle, Laplace, uniforme ; exact entier :
  Poisson, binomiale…) : `X * Y`, `exp(X)`, `hypot(X, Y)`… ; les combinaisons affines gardent
  l'accélérateur `lazy_sum`, aux mêmes bits (vérifié). Les variables des lois rigoureuses se lisent :
  un `wsl::real` exact (uniforme, exponentielle, normale : algorithme paresseux ; Bernoulli,
  binomiale, géométrique, uniforme discrète : inversion par le réel uniforme du flux). Coût mesuré
  du mode exact : 3,5 µs (X + Y), 26 µs (X Y), 130 µs (exp X).
- Nouveauté : `wsl::real::from_digits(d)`, le réel 0,d(0)d(1)… en base 2⁶⁴, chiffres lus à la
  demande ; `pow(x, y)` d'un `wsl::real` à exposant entier exact se calcule par carrés (x négatif
  permis).
- Rupture : empreintes des variables en mode exact (fonctions désormais correctement arrondies) ;
  `probability` dépend de `wsl::real`.

### probability
- Rupture : l'adaptateur `proba::distribution(N)` (une loi vue comme une distribution de `<random>`)
  est retiré : il tirait une loi directement (décision 72), sans utilisateur ; l'interopérabilité
  avec la bibliothèque standard attendra la maturité de la bibliothèque.

### probability, measure_theory
- Rupture : les lois ne se tirent plus (décision 72 ; #111, étape 3) : `N(g)`, `N(n, g)`,
  `proba::sample(N, g)` sont retirés (des lois et des constructions de `meas` qui sont des lois) ;
  « tirer selon N » = lire une variable de loi N, `proba::variable X{N}; X(g)`. L'algorithme de tirage
  reste une propriété interne de la loi (`N.sample(g)`, `proba::detail::sample`), lue par les
  variables ; `proba::distribution(N)` (adaptateur de `<random>`) reste.

### probability
- Rupture : le flux d'une variable de base est un SplitMix64 à compteur (décision 78 ; #111), et
  non plus philox 4×64 : `(X + Y)(g)` passe de 86 à 47 ns ; les valeurs tirées et les empreintes des
  variables changent ; le tirage des feuilles ne trie plus les identifiants.

### random, probability
- Nouveauté : `X()` (décision 72 ; #111, étape 2) : une issue nouvelle sur le générateur du fil
  courant, `wsl::random::thread_generator()` (un xoshiro256pp par fil, `thread_local`, sans verrou,
  `<wsl/random/thread_generator.hpp>`) ; `wsl::random::seed(n)` le réensemence, reproductible dans
  un programme à un seul fil (critère de reproductibilité, décision 77).

### probability
- Rupture : les issues ω (décision 72 ; #111, étape 1). `proba::outcome(g)` prend deux mots du
  générateur ; chaque variable de base tire dans son propre flux à compteur (`philox4x64`, clé de
  l'issue, identité de la variable) : `X(w)`, `Z(w)`, `proba::evaluate(w, X, Z)` sur une même issue,
  `X(g)` = `X(proba::outcome(g))`. L'ordre des lectures ne compte plus (la règle V2, ordre croissant
  des identifiants, est retirée) ; les valeurs tirées et les empreintes des variables changent.

### probability, numbers, special_functions
- Rupture : premier argument des lois du noyau, `RealType`, puis `IntType` (décisions 67 et 77 ;
  #109) : `binomial<RealType = double, IntType = std::int64_t>`, de même `geometric`,
  `discrete_uniform` ; `bernoulli` devient un modèle (`bernoulli<>` comme type).
- Nouveauté : lois sur les nombres rigoureux, `uniform`, `discrete_uniform`, `bernoulli`,
  `binomial`, `geometric`, `exponential`, `normal` en `wsl::rational` et `wsl::real`
  (`<wsl/probability/detail/rigorous.hpp>`) : moments et masses exacts dans ℚ
  (`binomial<wsl::rational>.pmf`, `uniform<wsl::rational>.cdf(rational)`), densités, répartitions
  et quantiles réels en précision arbitraire (`normal<wsl::rational>.quantile`), quantiles entiers
  décidés, `std::domain_error` hors du domaine (quantile hors de (0, 1), log-densité hors du
  support) ; une variable d'une loi rigoureuse ne se lit pas encore (#111). Test
  `probability.rigorous`.
- Nouveauté : `erf_inv` sur `wsl::real` (dichotomie puis Newton par intervalles), et `sf::erf_inv`
  sur `real`, `rational`, `certified`.

### probability, measure_theory, sets
- Rupture : les supports sont des `wsl::sets::interval<T>` (décision 76 ; #109), l'ancien
  `wsl::probability::interval` (`{lower, upper}`) est retiré : bornes par `S.lower()`, `S.upper()`,
  côtés infinis ouverts, égalité d'ensembles ; vecteurs, n-uplets, complexes et matrices dans l'ordre
  produit (`sets::detail::lattice`, spécialisé pour `square_matrix`). `measure_theory` lit les
  supports par `lower()` et `upper()` ; `probability` et `measure_theory` dépendent de `wsl::sets`.

### numbers, special_functions, elementary_functions
- Nouveauté : fonctions spéciales et `atan2` sur les nombres rigoureux (#125). `wsl::real` :
  `atan2`, `erf`, `erfc`, `lgamma`, `tgamma` en précision arbitraire (séries à reste majoré,
  Stirling et nombres de Bernoulli exacts par les nombres tangents, réflexion), lues d'un seul
  arrondi ; la constante d'Euler (`wsl::real::egamma()`, `egamma_v<wsl::real>` : Brent et McMillan).
  `sf::erf`… sur `wsl::real`, `wsl::integer`, `wsl::rational` (un réel) et `wsl::certified`
  (encadrement calculé par `wsl::real`, `<wsl/special_functions/numbers>`) ; `ef::atan2` sur
  `wsl::real` et `wsl::certified` (coupure et origine : indécidables). `special_functions` dépend de
  `wsl::number`. Test `numbers.real.special`.

### numbers
- Nouveauté : écriture décimale à précision choisie (décision 76 ; #128). `wsl::to_string(x)` et
  `wsl::to_string(x, n)` pour tous les nombres (`int`, `double`, `integer`, `rational`, `certified`,
  `real`), visibles par `wsl::to_string` ; `std::format` accepte `{:.n}`, `{:.nf}`, `{:.ne}`, `{:.{}}` ;
  chaque chiffre est l'arrondi correct, les chiffres garantis suivis de « … » quand le dernier n'est
  pas décidé ; `certified` sans précision : tous les chiffres garantis. Test `numbers.to_string`.
- Rupture : `wsl::real` exige la précision (`to_string(x)` et `std::format("{}", x)` ne compilent
  plus ; un flux prend sa précision) ; `wsl::real(q)` d'un rationnel de dénominateur 2^k est exact.

### numbers, sets, elementary_functions, mdarray
- Rupture : `wsl::interval<T>` est scindé (décision 76 ; #128). L'encadrement d'un nombre devient
  `wsl::certified<F>` (`<wsl/numbers/certified>`, F = `float`, `double`) : un nombre, né d'une valeur
  exacte ou d'un calcul, jamais de bornes données ; hors du domaine, `std::domain_error`, à cheval sur
  son bord, `wsl::undecidable` (au lieu de l'image ∩ domaine d'IEEE 1788) ; `double(x)` est l'arrondi
  correct ou `wsl::undecidable` ; lecture `lower`, `upper`, `midpoint`, `radius` ; `abs`, `min`,
  `max` ; l'interface d'ensemble (vide, `entire`, `contains`, `subset_of`, `intersection`,
  `convex_hull`, `identical`, `magnitude`, `mignitude`, `width`) est retirée, comme les intervalles
  d'entiers et de rationnels. Mélanges : `certified<double>(r)` d'un `wsl::real` (l'encadrement le
  plus serré), `certified + real`, `certified + rational` → `certified`. Les fonctions de `ef` et
  `mdarray` suivent (`elementary_functions/certified.hpp`, tests `numbers.certified`,
  `elementary_functions.certified`).
- Nouveauté : `wsl::sets::interval<T>` (`<wsl/sets/interval>`, cible `wsl::sets`) : une partie de
  l'ensemble que T représente, bornes fermées, ouvertes (`sets::open(a)`) ou infinies
  (`wsl::infinity`, déclaré dans `<wsl/number>`), ouverture normalisée dans ℤ et {faux, vrai},
  appartenance, inclusion, égalité, intersection, enveloppe convexe, somme, images affine et
  monotone ; test `sets.interval`.
- Rupture : `real::enclosure` est retiré (il rendait un ensemble de rationnels qui ne contenait pas
  un réel irrationnel) ; `wsl::certified<F>(x)` encadre un réel.
- Interne : la constante interne `infinity` de `fpa::detail` (vue par ef, sf, probability) devient
  `infinity_v`, pour ne pas masquer `wsl::infinity`.

### mdarray, numbers
- Nouveauté : `mdarray` sur les nombres de la bibliothèque (#110) : `wsl::rational` (contractions et
  sommes exactes), `wsl::integer`, `wsl::interval<double>` (encadrements, fonctions élémentaires),
  `wsl::real` (expressions lues d'un seul arrondi) ; test `mdarray.numbers`. `wsl::interval<T>` a un
  constructeur par défaut (le point [0, 0]) et ses bornes nulles sont +0.

### ci
- Interne : la CI d'une PR et `tools/check.sh` choisissent les tests et exemples par le graphe
  d'inclusion réel (un test n'est construit que s'il inclut, transitivement, un fichier modifié),
  et non plus par bibliothèque et dépendantes (#115) ; les références mpmath ne sont engendrées que
  si un test de précision qui en a besoin est construit.

### elementary_functions
- Nouveauté : les fonctions élémentaires sur `wsl::interval<float>` et `wsl::interval<double>`
  (décisions 61 et 65 ; #107) : `exp`, `exp2`, `expm1`, `log`, `log2`, `log10`, `log1p`, `sqrt`,
  `cbrt`, `atan`, `sin`, `cos`, `tan`, `hypot`, `pow`, encadrements certifiés à partir de l'arrondi
  correct, domaines d'IEEE 1788. `elementary_functions` dépend de `wsl::number` (et non de
  `wsl::interval` : réalisations écrites contre l'interface publique de l'intervalle).

### numbers (réels : fonctions), elementary_functions
- Nouveauté : fonctions élémentaires en précision arbitraire sur `wsl::real` (#108, seconde partie) :
  `exp`, `exp2`, `expm1`, `log`, `log2`, `log10`, `log1p`, `sin`, `cos`, `tan`, `atan`, `cbrt`,
  `pow`, `hypot`, en arithmétique de boules (inclusion garantie, restes de séries majorés) ;
  réduction de tout argument double (π et ln 2 à la précision de l'argument) ; constantes
  `wsl::numbers::*_v<wsl::real>` (sauf γ) ; `ef::exp(x)`… sur un `real` ; sur un `wsl::integer` ou
  un `wsl::rational`, le résultat est un `wsl::real` (ℚ n'est pas clos par exp, √… : décision 59). Plafond de précision de
  `wsl::real` ramené à 16 384 bits (coût des fonctions transcendantes).

### numbers (réels)
- Nouveauté : `wsl::real`, les réels calculables paresseux (décisions 61, 64 et 70 ; #108, première
  partie) : graphe partagé, arithmétique de boules à précision arbitraire (niveaux de 64 à 16 384
  bits), lecture en `float`/`double` correctement arrondie sur l'expression entière (Ziv),
  `enclosure(bits)` (un `wsl::interval<wsl::rational>`), comparaisons à trois valeurs et
  `wsl::less(x, y, bits)`, `+ − × ÷`, `abs`, `sqrt` ; indécidables signalés (`wsl::undecidable`,
  `wsl::undecided`) ; sûr entre fils (cache par niveau sous verrou). `wsl::interval<wsl::rational>`
  (ℚ, exact). Cible `wsl::real`.

### number, numbers, integer, rational
- Nouveauté : les nombres exacts (design/interfaces.md, décisions 58 à 60, 62, 74 et 75 ; #105).
  `<wsl/number>` : le concept `wsl::number` (liste fermée : `float`, `double`, entiers machine, types
  de la collection ; `long double` refusé), les traits `wsl::number_set_v<T>` et `wsl::guarantee_v<T>`.
  `<wsl/numbers/integer>` : `wsl::integer` (ℤ sans borne : `+ − ×`, `pow`, `div_euclid`,
  `rem_euclid`, `gcd`, `abs`, comparaisons, `static_cast<double>` correctement arrondi, conversions
  vérifiées depuis un flottant et vers un entier machine, écriture décimale). `<wsl/numbers/rational>` :
  `wsl::rational` (ℚ, forme réduite : `+ − × ÷`, `pow`, `floor`, `ceil`, valeur exacte d'un flottant,
  arrondi correct vers `float` et `double`) ; `integer / integer` est un `rational`. Un flottant mêlé
  à un nombre exact ne compile pas, avec un message (décision 60). Division des grands entiers par
  l'algorithme D de Knuth, pgcd binaire en place. Cibles `wsl::number`,
  `wsl::integer`, `wsl::rational`, `wsl::numbers` (décision 74).

### numbers (intervalles)
- Nouveauté : `wsl::interval<T>` (décisions 61, 64, 74 et 75 ; #106) : [a, b] certifié pour
  `float` et `double` (arrondi vers l'extérieur par les arrondis dirigés de `fpa`, encadrement le
  plus serré, IEEE 1788 : division par un intervalle qui contient 0, `sqrt` coupée au domaine,
  intervalle vide, bornes infinies), ⟦a, b⟧ exact pour un type entier ; `lower`, `upper`,
  `midpoint`, `radius`, `width`, `magnitude`, `mignitude`, `contains`, `subset_of`, `is_empty`,
  `is_entire`, `intersection`, `convex_hull` ; comparaisons à trois valeurs par `wsl::tribool`
  (`wsl::undecided`, connecteurs de Kleene, `wsl::undecidable` sur conversion en bool) ; constantes
  (`pi_v<interval<double>>`) et littéraux `_q` encadrés au plus juste. Cible `wsl::interval`.

### number, numbers (constantes)
- Nouveauté : constantes exactes évaluées dans le type rencontré (décisions 70 et 75 ; #105) : le
  littéral `_q` (`0.1_q` vaut 1/10 ; `using namespace wsl::literals;`), dans `<wsl/number>`, arrondi
  correct en `float` et `double` calculé à la compilation ; les constantes de `<numbers>` dans
  `wsl::numbers` (`pi`, `e`, `sqrt2`…, et `pi_v<T>`), `<wsl/numbers/constants>` ; expressions de
  constantes et d'entiers (`2 * pi`), conversion implicite, affichage. Refus à la compilation : une
  constante irrationnelle dans `rational`, un littéral non entier dans un type entier.

### cmake
- Correction : les relais sans extension périmés sont effacés avant d'écrire les nouveaux (un ancien
  relais-fichier `wsl/x` empêchait de créer le dossier `wsl/x/` quand `x` devient un parapluie).

### random
- Interne : les grands entiers des tirages exacts (`random::detail::big`) sont ceux de
  `wsl::integer` (mêmes résultats) ; `random` dépend de la cible `wsl::number`.

### floating_point_arithmetic
- Nouveauté : interface publique, la théorie des flottants (design/interfaces.md, décision 66 ; #22),
  pour `float` et `double` : représentation (`fpa::exponent`, `ulp`, `successor`, `predecessor`,
  concept `fpa::binary_format`) ; transformations exactes (`fpa::two_sum`, `fast_two_sum`,
  `two_product`, qui rendent `fpa::rounded_with_error<T>`, et `unfused_mul`) ; arrondis dirigés
  sans toucher au mode du processeur (`fpa::add`, `subtract`, `multiply`, `divide`, `sqrt`,
  `round<T>`, directions `fpa::to_nearest`, `toward_zero`, `toward_positive`, `toward_negative`) ;
  somme correctement arrondie dans une direction (`fpa::sum`). `two_product` reste exact sans fma
  matérielle pour un facteur au-delà de 2^995 ou un produit voisin du plus grand fini (mise à
  l'échelle par une puissance de deux). Interne : `long_accumulator::sign()`, la racine carrée
  évaluable à la compilation (venue d'`elementary_functions`).

### modes
- Rupture : `WSL_EXACT` (macro et option CMake) et l'étiquette `wsl::approximate` sont retirés
  (design/interfaces.md, décision 63). Une seule étiquette reste, `wsl::exact`, sur les types
  approchés : l'arrondi correct d'une opération prise isolément. Sans étiquette : l'approché.
  Retirés aussi : `wsl::approximate_t`, `wsl::default_algorithm`, `wsl::algorithm_mode`,
  `wsl::is_requirement`, `wsl::provides` (décision 65), et l'espace de noms en ligne
  `wsl::defaults_approximate` (les entités sont directement dans `wsl::`). Remplacer
  `f(x, wsl::approximate)` par `f(x)`.

### elementary_functions, special_functions
- Rupture : `wsl::approximate` n'est plus accepté (décision 63) ; sans étiquette, l'approché.

### mdarray
- Rupture : sans `WSL_EXACT`, les contractions implicites et `sum(j)(…)` sont toujours approchées ;
  `sum(…, wsl::exact)` reste exacte ; `prod(…, wsl::approximate)` s'écrit `prod(…)` (décision 63).

### probability, measure_theory, random
- Rupture : `wsl::approximate` n'est plus accepté par les tirages et les opérations des lois
  (`N(g, wsl::approximate)` → `N(g)`, `N.cdf(x, wsl::approximate)` → `N.cdf(x)`) ; le tirage par
  défaut reste approché, `wsl::exact` le tirage exact (décision 63).

## [0.6.0] — 2026-11-30

### modes
- Nouveauté : le concept `wsl::approximate_allowed<M...>` (étiquettes acceptées par une opération sans
  version exacte, décision 57).

### elementary_functions, special_functions
- Rupture : `wsl::exact` (demandé, ou défaut sous `WSL_EXACT`) est refusé par une contrainte
  `requires approximate_allowed<M...>` au lieu d'un `static_assert` : le refus est détectable
  (`requires { sf::erf(x, wsl::exact); }` est faux), et le message de l'erreur cite
  `approximate_allowed` (décision 57). `mdarray` redit « pas de version exacte ».

### floating_point_arithmetic
- Nouveauté (interne, `detail`) : `long_accumulator`, accumulateur long (petit superaccumulateur de
  Neal) : somme exacte de doubles et de produits de doubles, arrondie une fois vers `double` ou
  `float` (décision 52, #67).
- Nouveauté (interne, `detail`) : `large_long_accumulator`, grand superaccumulateur de Neal (une case
  par signe et exposant), mêmes bits que `long_accumulator`, deux fois plus rapide sur les longues
  sommes ; mdarray le prend pour une somme exacte de plus de 16384 termes, tableaux entiers et
  sommes le long d'axes, produits scalaires compris (produits par two_product avec une fma
  matérielle, quand ils sont exacts) (#71).

### measure_theory
- Nouveauté : le concept `meas::measure` (un espace de points, `value_type`, et une mesure de
  référence) et ses objets-fonctions `meas::reference_measure`, `meas::density`,
  `meas::log_density`, `meas::total_mass`, `meas::reference_measure_t<M>` ; tout le reste est une
  capacité, détectée sur les membres (décisions 53 à 55, #21).
- Nouveauté : les constructions de mesures. Elles ne définissent que la théorie de la mesure :
  référence, densité, log-densité, masse totale, support, structure (décision 56). Quand toutes
  leurs composantes sont des lois, les opérations de probabilités s'y ajoutent par le domaine de
  `probability` (`<wsl/probability/constructions>`) : `pdf`, `pmf`, `cdf`, `quantile`, moments,
  entropie, tirage `X(g)` ; `meas::product(N, meas::lebesgue)` n'a ni `cdf` ni tirage.
  - `meas::tensor_power<n>(μ)` et `meas::tensor_power(μ, n)` : puissance tensorielle μ^⊗n (points
    `std::array` ou `std::vector`) ; tirage exact si celui de μ l'est.
  - `meas::product(μ₁, …, μₙ)` (`product_measure`) : points `std::array` (mêmes types) ou
    `std::tuple` ; tirage de chaque composante dans l'ordre (mêmes bits que l'ancien
    `proba::product_measure`).
  - `meas::pushforward(μ, f)` (`pushforward_measure<M, F>`) : application quelconque (tirage seul),
    `meas::affine({.scale, .shift})` (composition des images affines ; `family()`),
    `meas::increasing(f, f⁻¹[, (f⁻¹)'])` et `meas::decreasing` ; `image(x)`, `preimage(y)` ; mêmes
    calculs et mêmes tirages que les anciens `proba::affine` et `proba::pushforward`.
  - `meas::weighted_sum(meas::weighted(w, μ)…)` (`weighted_sum_measure`) : masse totale et densité
    Σ wᵢ fᵢ (un arrondi) ; le mélange de lois est `proba::mixture`.
  - `meas::convolution(μ, ν)` (`convolution_measure`) : cumulants, convolution exacte des mesures
    discrètes ; mêmes calculs et mêmes tirages que l'ancien `proba::convolution`.
- Nouveauté : les identités des familles de lois viennent avec la loi (décision 56, règle des
  opérateurs) : le membre `X.pushforward(f)` (une mesure, ou un `std::optional` pour une identité
  sous condition) et la fonction amie cachée `convolution(P, Q)`, essayée dans les deux ordres.
- Nouveauté : la référence d'une construction est la même construction appliquée aux références
  (décision 56), simplifiée quand une forme est connue : f#ν pour une image (Lebesgue ou comptage
  pour une image affine ou monotone de l'un d'eux), Σ νᵢ pour une somme pondérée de références
  différentes (λ + δ₀), ν₁ ∗ ν₂ pour une convolution ; δₓ est sa propre référence.
- Nouveauté : mesures de référence (provisoires, décision 55) `meas::dirac(x)`,
  `meas::sphere_surface<n>()` et `(n)`, `meas::simplex<n>()` et `(n)`,
  `meas::symmetric_matrices_measure`, `meas::hermitian_matrices_measure` ; λ et le comptage ont une
  densité 1 par rapport à eux-mêmes.
- Nouveauté : contexte en paramètre (décision 56) : `dirac_measure<T, Context>` (la loi de Dirac est
  son contexte de probabilités), `orthogonal_group_haar_measure<V, N, Context>`,
  `unitary_group_haar_measure<V, N, Context>` (mesures de Haar normalisées de O(n), U(n), de
  densité 1) ; égalité et conversions entre contextes.
- Nouveauté : `meas::density`, `meas::log_density` prennent les étiquettes de mode : exactes pour
  les mesures de référence (λ, comptage, Dirac, Haar), approchées pour les constructions (un produit
  de densités arrondies n'est pas l'arrondi correct).
- Rupture : les mesures de référence sont des objets typés : `meas::lebesgue` est
  `lebesgue_measure<double>{}` ; les étiquettes `counting` et `surface` deviennent
  `counting_measure<T>` et `sphere_surface_measure<T, N>`. La bibliothèque dépend désormais de
  `random` et des fonctions.

### probability
- Rupture : `proba::reference_measure_t` disparaît ; la mesure de référence d'une loi se lit par
  `meas::reference_measure(X)` (membre `reference_measure()`), déduite par `law_interface` (`pmf` :
  comptage, `pdf` sur un réel : Lebesgue), déclarée par les lois multivariées continues
  (normale et Student multivariées, boule : λⁿ ; sphère : surface ; Dirichlet : simplexe ;
  Wishart, inverse-Wishart, GOE : matrices symétriques ; GUE : matrices hermitiennes). Les lois
  de Haar, sans densité, n'ont pas de mesure de référence.
- Rupture : `laws::haar_orthogonal` et `laws::haar_unitary` deviennent `laws::uniform_orthogonal_group`
  et `laws::uniform_unitary_group` (alias : écrire `<…>`), contextes de probabilités des mesures de
  Haar normalisées, qui sont leur référence (densité 1) ; mêmes tirages.
- Rupture : chaque opération des lois (`pdf`, `log_pdf`, `pmf`, `log_pmf`, `cdf`, `ccdf`,
  `quantile`, `cquantile`, `mean`, `variance`, `skewness`, `excess_kurtosis`, `entropy`, `median`,
  `mode`, `density`, `support`) et des constructions prend les étiquettes de mode (décision 57),
  comme les objets-fonctions (`proba::cdf(X, x, wsl::approximate)`). Une opération sans version
  exacte refuse `wsl::exact` par la contrainte `approximate_allowed` ; sous `WSL_EXACT`, `N.cdf(x)`
  ne compile plus sans `wsl::approximate` (les appels internes de la bibliothèque l'écrivent).
  Exactes : les supports, la loi de Dirac, la moyenne et le support des lois uniformes sur O(n).
  Les concepts `has_cdf`, `has_mean`… testent la capacité en approché, quel que soit le défaut.
- Rupture : `proba::convolution` → `meas::convolution`, `proba::convolution_law<A, B>` →
  `meas::convolution_measure<A, B>` ; `<wsl/probability/convolution>` disparaît ; les identités
  `sum_closure(X, Y)` deviennent des fonctions amies cachées `convolution(X, Y)` des lois (normale,
  Cauchy, Poisson, χ² ; sous condition : gamma, exponentielles, binomiales), et `has_sum_closure`,
  `sum_closed` disparaissent.
- Rupture : `proba::mixture` devient un objet-fonction défini comme `normalize ∘ meas::weighted_sum` :
  `auto M = proba::mixture(meas::weighted(0.3, N), meas::weighted(0.7, G))` (au lieu de
  `proba::mixture M(proba::weighted(0.3, N), …)`) ; son type est
  `proba::normalized_measure<meas::weighted_sum_measure<L...>>` (mêmes calculs, mêmes tirages,
  `base()` rend la somme pondérée) ; `proba::weighted` → `meas::weighted` (membres `weight`,
  `component`).
- Rupture : `proba::affine(X, {.scale, .shift})` → `meas::pushforward(X, meas::affine({.scale, .shift}))` ;
  `proba::affine_image<L>` → `meas::pushforward_measure<L, meas::affine_map>` (accesseur `base()`
  au lieu de `law()`) ; `proba::pushforward`, `increasing`, `decreasing` → ceux de `meas` (membre
  statique `is_increasing`) ; `<wsl/probability/affine>` et `<wsl/probability/pushforward>`
  disparaissent ; les identités `affine_closure(X, a, b)` et `scale_closure(X, c)` fusionnent dans le
  membre `X.pushforward(meas::affine_map)` des lois (décision 56 : une mesure, ou un
  `std::optional` pour une identité sous condition) ; `affine_closed` et `scale_closed` sont dans
  `law.hpp`. La marginale de `multivariate_student_t` est une
  `meas::pushforward_measure`.
- Rupture : `proba::product_measure` disparaît au profit de `meas::product` (décision 53) ; les
  points d'un produit de lois de même type de valeurs sont un `std::array` (et non plus un
  `std::tuple`) ; `std::get`, les liaisons structurées et les accolades restent valables.
- Nouveauté : `total_mass()` (1) sur toutes les lois.
- Nouveauté : `laws::dirac<T>` (`{.point}`), la loi de Dirac : tirage exact sans consommer le moteur,
  répartition, quantiles, moments, support ; avec `proba::mixture`, une loi gonflée en zéro (référence
  δ₀ + λ). La référence d'un mélange est celle de sa somme pondérée.
- Nouveauté : moments rationnels exacts (décision 57, point 2) : sur `wsl::exact` (et par défaut sous
  `WSL_EXACT`), l'arrondi correct de la valeur exacte, calculée en rationnels exacts
  (`detail::exact_rational`, grands entiers) : exponentielle (moyenne, variance), gamma (moyenne,
  variance, mode, kurtosis), uniforme (moyenne, médiane, variance, kurtosis), uniforme discrète
  (moyenne, variance), Bernoulli (variance), normale (variance), Laplace (variance), χ² (variance,
  mode, kurtosis), binomiale (moyenne, variance, mode, kurtosis), géométrique (moyenne, variance,
  kurtosis), bêta (moyenne, variance), Student (variance, kurtosis), Fisher (moyenne, variance, mode),
  Pareto (moyenne, variance, kurtosis), triangulaire (moyenne, variance, kurtosis), logistique
  (kurtosis), binomiale négative (moyenne, variance, mode, kurtosis), hypergéométrique (moyenne,
  variance), Skellam (kurtosis), bêta-binomiale (moyenne, variance) ; constantes et paramètres rendus
  tels quels (moyennes de la normale, de Laplace, de Poisson, de Skellam, médianes de Cauchy…)
  acceptés. Vérifiés au bit près contre les fractions exactes (famille de références `moments`,
  double et float). En approché, rien ne change.
- Nouveauté : composées structurelles exactes (décision 57, point 4) : la moyenne et la variance
  d'un produit ou d'une puissance tensorielle de lois recopient celles des composantes dans le mode
  demandé, exactes si chacune l'est (`meas::product(N, G).mean(wsl::exact)`) ; les supports des
  constructions prennent les étiquettes et sont exacts. Les opérations calculées restent approchées.
- Nouveauté : test `probability.exact_default`, sous `WSL_EXACT` : toutes les opérations de 79 lois,
  constructions et variables, en approché.
- Nouveauté : `<wsl/probability/constructions>` : les règles de probabilités sur les constructions
  de `meas` et l'extension du domaine `proba::domain` (décision 56).
- Nouveauté : `proba::normalize(μ)` (`normalized_measure<M>`), mesure finie divisée par sa masse.
- Correction : Weibull, von Mises et Wishart masquaient `log_density` par un outil interne du même
  nom (`meas::log_density` ne compilait pas sur ces lois) ; il devient `log_density_dd`.

### random
- Interne : `detail::affine_scaled`, `saturated_sum`, `saturated_difference`, `at_least`, `at_most`
  et `smallest_true` passent de `probability` à `random` (arithmétique partagée avec
  `measure_theory`).

### mdarray
- Nouveauté : les fonctions élément par élément prennent les étiquettes de mode (décision 52, #50) :
  `exp(x, wsl::exact)`, `pow(x, y, wsl::exact)`, `erf(x, wsl::approximate)`, dans les deux mondes
  (tableaux entiers et axes). Une fonction sans version exacte (`erf`, `lgamma`… de `sf` ;
  `asin`, `acos`, hyperboliques de `<cmath>`) refuse `wsl::exact` à la compilation.
- Nouveauté : sommes exactes (décision 52, #67) : `sum(x, wsl::exact)`, `sum(j, wsl::exact)(…)`
  (produits de deux facteurs sans erreur, un seul arrondi, indépendantes de l'ordre) ;
  `sum(j, wsl::approximate)(…)`, `prod(x, wsl::approximate)`, `prod(j, wsl::approximate)(…)`.
- Rupture (sous `WSL_EXACT` seulement) : toutes les sommes de flottants y sont exactes, contractions
  implicites comprises (`y[i] = A[i, j] * x[j]`), et plus lentes ; `prod` y exige `wsl::approximate`.
- Rupture (sous `WSL_EXACT` seulement) : les fonctions suivent le défaut du projet ; `exp(x)` y est
  correctement arrondie, et `erf(x)` ou `asin(x)` ne compilent plus sans `wsl::approximate`.

## [0.5.0] — 2026-11-30

### elementary_functions, special_functions, floating_point_arithmetic
- Rupture : un seul mode de reproductibilité (décision 51, #53). Le compilateur peut désormais
  fusionner les produits en fma partout : sur une cible avec fma (arm64, `-march=x86-64-v3`…),
  une fonction approchée peut changer d'un arrondi par rapport à v0.4.0, dans les mêmes bornes
  d'erreur ; sans fma (x86-64 de base), les bits sont ceux de v0.4.0 (empreintes inchangées).
  `wsl::exact` rend toujours les mêmes bits partout. Le socle double-double des fonctions
  incomplètes et de Bessel suit la même règle.
- Interne : `fpa::mul<R>` et le paramètre de mode `R` disparaissent ; seule reste la barrière
  de justesse `unfused_mul`. `detail::pinned_portable` devient `detail::pinned_approximate`
  (figé en approché). Test `special_functions.no_contraction` retiré ; empreintes vérifiées
  sur les cibles sans fma seulement.

### random, probability
- Rupture (cibles avec fma seulement) : les lois appellent les fonctions de `ef` et `sf`, où la
  fusion en fma est désormais permise (décision 51, #54) : sur une cible avec fma, une fonction
  de loi ou un tirage approché peut changer d'un arrondi par rapport à v0.4.0, et une décision
  de rejet peut alors basculer et décaler la suite tirée. Sans fma, mêmes bits qu'en v0.4.0 ;
  tirages exacts identiques partout.
- Interne : `detail::fmul` devient `unfused_mul` partout (aucun bit changé ; tri des barrières :
  #60) ; `random/detail/portable_math.hpp` devient `float_math.hpp`.

### mdarray
- Rupture : un seul mode (décision 51, #55). Les fonctions élément par élément (`exp`, `log`,
  `sin`, `pow`, `erf`, `lgamma`…) viennent désormais de `ef` et `sf`, en approché (erreur
  < 0,51 ulp, `constexpr`, indépendantes de la libm) au lieu de `<cmath>` ; `<cmath>` reste pour
  `asin`, `acos`, les fonctions hyperboliques (#57) et les fonctions exactes par nature (`abs`,
  `floor`, `fmin`…). Elles n'acceptent plus `long double`. La fusion en fma est permise partout ;
  `wsl::deterministic(…)`, `wsl::portable(…)` et `wsl::assume_portable` disparaissent (une
  fonction de l'utilisateur s'écrit sans signature), comme l'option `WSL_PORTABLE` pour mdarray.
- Interne : `mode.hpp` (réécriture des arbres, produit à barrière vectorielle) retiré ; tests
  `mdarray.modes*` remplacés par `mdarray.reproducibility`.

### modes
- Rupture : l'axe de la reproductibilité disparaît (décision 51, #56) : plus de `wsl::deterministic`,
  `wsl::portable`, `wsl::assume_portable`, `wsl::reproducibility_mode`, `wsl::reproducibility_of`,
  `wsl::default_reproducibility` ni d'option `WSL_PORTABLE` ; les étiquettes ne sont plus appelables
  en enveloppe. Correction : effacer ces étiquettes (le résultat est reproductible à build égal ;
  `wsl::exact` donne les mêmes bits partout). L'espace de noms en ligne du défaut devient
  `defaults_approximate` ou `defaults_exact`.

## [0.4.0] — 2026-11-29

### elementary_functions
- Voie exacte plus rapide dans ses cas les plus lents (résultats inchangés) : `expm1` et `log1p`
  près de 0, de 365 et 378 ns à 56–88 et 24–64 ns (coefficients tabulés en double-double, sans
  division, et moins de pas en double-double).
- Nouveauté : **`pow` correctement arrondie** sur `wsl::exact`, en `double` et en `float` :
  toutes les fonctions élémentaires le sont désormais. Voie rapide : y log x et exp en
  double-double, borne lue sur |y log x| et |y| ; milieux exacts (x^y = milieu de deux
  flottants : y = n/2^k, k ≤ 5, 0 < y ≤ 35) reconnus en entiers et arrondis au pair ; voie
  précise (Ziv) : y log x puis exp en virgule fixe. Coût mesuré : 69 ns (48 approchée) près de
  x = 1, 80 ns (48) pour de grands |y log x| (borne de `log_accurate` resserrée d'après sa
  mesure : 2^-72,1 en relatif, 2^-80,7 en absolu). Tests de refus : `ef` n'a plus de fonction sans
  version exacte (refus d'`exact` éprouvé sur `special_functions`).
- Nouveauté : **`cbrt` et `hypot` correctement arrondies** sur `wsl::exact`, en `double` et en
  `float`. Voie rapide : test d'arrondi sur le pas de Newton à résidu exact (borne lue sur le
  résidu pour `cbrt`) ; cas indécis : comparaison exacte aux milieux en virgule fixe (m³ contre
  x, m² contre x² + y²), milieux exacts de `hypot` (triplets de Pythagore) arrondis au pair,
  `hypot` sous-normal en entiers. Coût mesuré : `cbrt` exacte 34 ns (20 approchée), `hypot`
  18 ns (15). La version approchée de `hypot` arrondit deux fois quand le résultat est
  sous-normal (73 cas sur 2 millions de tirages) : la version exacte, non.

### Toutes les bibliothèques
- Références des fonctions : une famille par module de `tools/elementary_functions/references/`
  (11 familles, chacune avec sa graine), comme les lois ; `generate.py` ne fait plus que les tables.
  Un changement d'une fonction ne recalcule plus que sa famille, et plus les lois (elles
  déclaraient tout `generate.py` comme entrée) ; points de test renouvelés pour les familles
  qui partageaient la graine commune. gmpy2 accélère mpmath (5 à 15 % mesurés), sans changer
  un octet des références (vérifié sur toutes les familles, lois comprises).
- CI : les valeurs de référence qui manquent au cache sont calculées une seule fois, par le bloc
  Références (Linux), que les autres blocs attendent ; chaque runner les recalculait (≈ 30 min
  sur les Mac quand un générateur change).
- CI : la fusion automatique d'une PR enchaînée (base autre que main) est désactivée, avec un
  commentaire, jusqu'à son recalage sur main ; elle la fusionnait dans sa branche de base.
- release.sh : la PR de version met aussi à jour la version citée par le README.
- `WSL_EXACT` : le mode strict est confirmé, pour les preuves (décision 50) : tout ce qui
  compile est exact, et ce qui ne peut pas l'être ne compile qu'avec `wsl::approximate` écrit en
  clair. Aucun changement de comportement.

## [0.3.0] — 2026-11-29

### elementary_functions
- Nouveauté : **`sin`, `cos`, `tan`, `atan` et `atan2` correctement arrondies** sur
  `wsl::exact`, en `double` et en `float`. Voie rapide par les noyaux double-double existants
  (borne retenue 2^-66) ; voie précise : réduction modulo π/2 par 2/π sur 2560 bits (exacte
  jusqu'aux plus grands doubles), séries de sin et cos, tan par division remise à l'échelle
  près des pôles, atan par réduction autour de π/4, atan2 d'après le rapport mis à l'échelle
  (rapports extrêmes et angles sous-normaux compris) ; 2/π et π/2 engendrés. Coût mesuré :
  `sin` exacte 49 ns (46 approchée, arguments jusqu'à 700), `atan` 36 ns (29).
- Nouveauté : **`log`, `log2`, `log10` et `log1p` correctement arrondies** sur `wsl::exact`,
  en `double` et en `float` (méthode de Ziv). Voie rapide par le noyau double-double de
  `pow` (borne retenue : 2^-66 en relatif plus 2^-76 en absolu), Taylor en double-double
  pour `log1p` près de 0 ; voie précise : `2 atanh((m − 1)/(m + 1))` en virgule fixe (division
  longue ajoutée à `fixed_point.hpp`), série relative près de 1, ln 10 sur 1024 bits engendré.
  Coût mesuré : `log` exacte 21 ns (11 approchée), `log1p` 58 ns (13). 150 points proches
  d'un milieu par fonction dans les références.
- Nouveauté : **`exp`, `exp2` et `expm1` correctement arrondies** sur `wsl::exact` (méthode de
  Ziv, décision 41), en `double` et en `float`, dans les deux modes (l'arrondi correct est
  unique : même résultat partout). Voie rapide en double-double (erreur relative ≤ 2^-64,
  test d'arrondi), voie précise en virgule fixe multiprécision
  (`floating_point_arithmetic/detail/fixed_point.hpp`), dont la précision augmente jusqu'à
  la décision. Coût moyen mesuré (Mac Intel) : `exp` exacte 28 ns contre 8 ns approchée.
  Tests : égalité avec l'arrondi correct de mpmath, dont 150 points par fonction choisis
  parmi 60 000 pour leur proximité d'un milieu (voie précise). `wsl::exact` reste refusé par
  les autres fonctions ; sous `WSL_EXACT`, exp, exp2 et expm1 compilent désormais.

### special_functions
- Correction : `lgamma` et `tgamma` en double perdaient jusqu'à 2^-55 en absolu quand
  l'argument du développement porte une partie basse (petits x, par lgamma(1 + x) − log x,
  et réflexion pour x < 0) : la partie basse était corrigée par la dérivée au centre du
  développement, et non au point. `tgamma` atteignait 0,53 ulp (x = 0x1.5d38bf87a0771p-3),
  au-delà de sa borne ; erreur maximale mesurée revenue à 0,507 ulp (#31). Rupture :
  empreintes de `lgamma` et `tgamma` en double changées.

### Toutes les bibliothèques
- CI : une PR de Dependabot en retard sur main est recalée et sa CI relancée automatiquement.
- CI : Dependabot trimestriel ; ses PR renommées selon la convention et fusionnées
  automatiquement quand la Synthèse est verte.

## [0.2.0] — 2026-11-28

### Toutes les bibliothèques
- CI : un bloc sauté s'affiche sous son seul nom (« Release »), sans l'expression brute.
- Charte du circuit de déploiement (design/interfaces.md, décisions 43 à 49) ; CLAUDE.md et
  README à jour ; feuille de route en tickets GitHub.
- Boucle locale : `tools/check.sh` compare à main (comme la CI d'une PR), vérifie une copie
  figée (`build/check-src`) pour qu'on puisse modifier le dépôt pendant, résume par
  `tools/ci/summary.py` et enregistre l'état vérifié vert ; hook d'avant push
  (`tools/git-hooks/pre-push`, `git config core.hooksPath tools/git-hooks`) qui refuse un push
  dont le code n'est pas cet état ; `tools/release.sh prepare|tag X.Y.Z` (PR de version, puis
  tag) ; tâche VSCode « Vérification rapide ».
- CI restructurée : blocs Release, Sanitizers, FMA (GCC 14, Clang 18, Apple Clang sur macOS 26
  Intel) et Paquet CMake, puis Synthèse, seul contrôle exigé par la protection de main ; PR :
  bibliothèques touchées par la PR, run annulé au push suivant ; fusion dans main : run léger
  (cache des références, Synthèse) ; tag : Publication seulement (`tools/ci/release_notes.sh`).
  Cache des références et de ccache (binaire officiel 4.14.3, empreinte figée), résumés et
  annotations (`tools/ci/summary.py`), journaux joints en cas d'échec. Étiquettes de domaine
  automatiques, notes de version groupées par nature, Dependabot mensuel, caches d'une PR
  effacés à sa fermeture, modèle de PR.
- Compilation des tests plus rapide : valeurs de référence (mpmath) dans un **magasin
  adressé par contenu** (`cmake/reference_store.cmake` ; clé : générateurs, modules et version
  de mpmath, désormais figée à 1.4.1 ; magasin `~/.cache/wsl/references`, ou
  `WSL_REFERENCE_STORE`), partagé par tous les dossiers de build : un dossier neuf restaure les
  12 familles en moins d'une seconde au lieu de 10 minutes de calcul ; deux générateurs à la
  fois au plus. Presets en Ninja ; ccache employé s'il est installé (`WSL_CCACHE`).
- Documentation : `docs/`, un guide par domaine (`docs/<domaine>/README.md`) et un index
  (conventions, modes de calcul) ; README réécrit par domaine. Exemples rangés par domaine,
  `examples/<domaine>/<tâche>.cpp`, lancés comme tests `example.<domaine>.<tâche>`
  (étiquette `example`) : fonctions élémentaires et spéciales, tirages, lois, processus,
  mdarray, permutations.
- Rupture : l'en-tête de transition `<wsl/special>` (espace `wsl::special`) et sa cible
  `wsl::special` sont retirés ; les fonctions sont dans `wsl::elementary_functions`
  (`<wsl/elementary_functions>`) et `wsl::special_functions` (`<wsl/special_functions>`), avec
  leurs modes. `wsl::special_functions` ne réexporte plus les fonctions élémentaires
  (`sf::exp` n'existe plus : `ef::exp`). `probability` ne rend plus visibles sans
  qualification les noms de `random` et des mesures de référence (en-tête interne
  `probability/detail/transition.hpp` remplacé par `detail/base.hpp`). Aucun bit ne change.
- Rupture, `wsl::random` et `wsl::probability` : le tirage est **approché par défaut**
  (design/interfaces.md, décisions 24 à 27) : `X(g)` prend la variante approchée de la loi si
  elle en a une (la ziggourat pour la normale…), son seul tirage sinon ; `X(g, wsl::exact)`
  demande le tirage exact, refusé à la compilation pour une loi qui n'en a pas.
  `wsl::random::fast` disparaît (remplacé par `wsl::approximate`), comme
  `uniform_real_fast` : `rnd::uniform_real(g)` est approché, `rnd::uniform_real(g,
  wsl::exact)` exact. `X(n, g, étiquettes…)`, `sample(X, g, étiquettes…)` et les variables
  aléatoires suivent la même règle. Les tirages restent portables au bit près ; l'axe de la
  reproductibilité est accepté sans effet. Les appels internes de la bibliothèque tirent
  leurs composantes par le tirage natif de chaque loi, pour qu'un tirage exact le reste. Les
  empreintes des tests sont relevées sur le tirage natif (`wr::native`), inchangées.
- `WSL_EXACT` (provisoire, design/interfaces.md, décision 41) : mode strict, `exact` par défaut
  partout ; une fonction sans version exacte est refusée à la compilation, même appelée sans
  étiquette (`elementary_functions.compile_fail.global_exact`).
- `wsl::special_functions` : chaque fonction prend ses étiquettes de mode, comme
  `elementary_functions` (déterministe par défaut, `wsl::portable` sur demande,
  `wsl::exact` refusé : aucune n'est correctement arrondie) ; tout appel interne porte son
  mode, un appel qui l'oublie ne compile pas. Bornes inchangées dans les deux modes, vérifiées
  sous `-ffp-contract=fast` (`special_functions.precision`). Mesuré, déterministe contre
  portable : `erf` ×1,31, `erfc` ×1,45, `tgamma` ×1,29, `lgamma` ×0,90 (plus lente : le
  compilateur y ordonne moins bien les fma). Le socle double-double (`detail/extended.hpp`,
  `detail/loader.hpp`) reste toujours portable, en attendant sa conversion avec random.
- `wsl::elementary_functions` : chaque fonction prend ses étiquettes de mode
  (design/interfaces.md, décisions 24 à 27, 38) : `ef::exp(x)` est déterministe (le défaut :
  le compilateur peut fusionner des produits), `ef::exp(x, wsl::portable)` donne les mêmes
  bits partout ; `wsl::approximate` est accepté, `wsl::exact` refusé à la compilation sauf
  par `sqrt`, correctement arrondie. Les barrières sont classées : `fpa::mul<R>`
  (portabilité, selon le mode) ou `fpa::unfused_mul` (justesse : la réduction de Cody-Waite,
  le résidu du logarithme). Bornes inchangées dans les deux modes (< 0,51 ulp en double,
  vérifiées sous `-ffp-contract=fast` : `elementary_functions.precision`). Mesuré
  (i7-9750H, `-O3 -march=native -ffp-contract=fast`), mode déterministe contre portable :
  `exp` ×1,21, `exp2` ×1,49, `expm1` ×1,31, `log` ×1,32, `sin` ×1,35, `cbrt` ×1,11,
  `atan` ×1,08. special_functions, random et mdarray appellent encore la version portable
  (transition), jusqu'à leur propre conversion.
- Rupture : `wsl::random` est découpée (design/interfaces.md, décisions 37, 39, 40) :
  `wsl::random` garde les moteurs, désormais dans le catalogue `wsl::random::engines`
  (`wsl::random::engines::pcg64`…), les fonctions de tirage (`random_bits`, `uniform_below`,
  `uniform_int`, `uniform_real`, `uniform_real_fast`, `bernoulli_trial`, `shuffle`) et les
  tirages exacts ; `wsl::probability` reçoit le concept de loi, le catalogue
  `wsl::probability::laws` (`wsl::probability::laws::normal`…), les variables aléatoires et,
  provisoirement, l'algèbre des lois ; `wsl::probability::stochastic_processes` les processus
  (catalogue `processes`, `trajectory`) ; `wsl::measure_theory` les mesures de référence
  (`lebesgue`, `counting`, `surface`). En-têtes : `<wsl/random>`, `<wsl/probability>`,
  `<wsl/probability/laws/normal>`, `<wsl/probability/stochastic_processes>`… Comportement et
  empreintes inchangés ; ziggourat régénérée (identique hors en-tête). Tests :
  `random.engines`, `random.uniform`, `probability.laws`, `probability.precision`…
- Rupture : `wsl::special` est découpée en trois bibliothèques (design/interfaces.md, décision
  37) : `wsl::floating_point_arithmetic` (primitives flottantes, encore internes),
  `wsl::elementary_functions` (`sqrt`, `cbrt`, `hypot`, `exp`, `exp2`, `expm1`, `log`, `log2`,
  `log10`, `log1p`, `pow`, `sin`, `cos`, `tan`, `atan`, `atan2`) et `wsl::special_functions`
  (`lgamma`, `tgamma`, `digamma`, `beta`, `lbeta`, `erf`, `erfc`, `erf_inv`, `erfc_inv`,
  `gamma_p`, `gamma_q` et leurs inverses, `ibeta`, `ibetac` et leurs inverses,
  `cyl_bessel_i`), une notion par chapitre du DLMF (`<wsl/special_functions/gamma>`…). Leur
  code vit dans l'espace de noms en ligne du défaut. `<wsl/special>` et la cible
  `wsl::special` réexportent ces noms sous `wsl::special`, le temps de la refonte de random et
  de mdarray. Comportement et empreintes inchangés ; tables régénérées (`tools/
  elementary_functions/generate.py`, identiques hors de leur en-tête). Tests :
  `special_functions.precision`, `special_functions.fingerprints`,
  `special_functions.no_contraction`.
- Nouvel en-tête de vocabulaire `<wsl/modes>` (cible `wsl::modes`, design/interfaces.md,
  décisions 24 à 27) : étiquettes `wsl::deterministic`, `wsl::portable`, `wsl::approximate`,
  `wsl::exact`, en argument ou en enveloppe ; concepts `reproducibility_mode`,
  `algorithm_mode`, `mode` ; défauts `wsl::default_reproducibility` et
  `wsl::default_algorithm` (options CMake `WSL_PORTABLE`, `WSL_EXACT`), placés dans un espace
  de noms en ligne qui en porte le nom ; trait `wsl::provides<F, M>` ; signature
  `wsl::assume_portable(f)`.
- Rupture : le paquet s'appelle `wsl` (`find_package(wsl)`, `FetchContent_Declare(wsl …)`),
  la cible de tout le dépôt `wsl::wsl` (au lieu de `wsl_libraries` et `wsl::libraries`), et
  les options CMake perdent leur préfixe `LIBRARIES_` : `WSL_BUILD_TESTS`,
  `WSL_BUILD_EXAMPLES`, `WSL_SANITIZERS`, `WSL_WERROR`, `WSL_AFFECTED_BY`,
  `WSL_MDARRAY_REPRODUCIBLE` (design/interfaces.md, décision 33). Les cibles peuvent porter
  des « :: » (`wsl::random::engines`, décision 31) ; une cible parent inclut ses enfants.
- Tests rangés comme les espaces de noms et nommés d'après leur chemin
  (`tests/mdarray/axis.cpp` → `mdarray.axis`, décision 32), avec des étiquettes CTest de
  nature (`properties`, `precision`, `fingerprints`, `modes`, `compile_fail`) et de coût
  (`long`, exclu du préréglage debug) ; special et random suivront avec leur découpage.
- Contrôle des inclusions (`infrastructure.includes`) : chaque `#include <wsl/…>` d'un
  en-tête relève de sa bibliothèque, d'un de ses enfants ou de ses dépendances.
- Rupture : `array2d`, `graded`, `graded_io`, `elo` et `progress` quittent le catalogue pour
  `legacy/`, figées (ni construites, ni testées, ni installées) en attendant leur refonte
  (design/interfaces.md, décision 36 ; destinations dans `legacy/README.md`) ; `dlist`
  quitte le dépôt. Les projets figés sur `v0.1.0` ne sont pas touchés.
- `tools/cpp-init` quitte le dépôt pour un dépôt à lui (outil personnel, décision 35).
- Les documents de conception passent de `docs/` à `design/` (`docs/` accueillera la
  documentation pour l'utilisateur, décision 32).
- En-têtes sans extension, la forme documentée désormais (design/interfaces.md, décision 30) :
  `#include <wsl/random>`, `#include <wsl/random/engines>`, `#include <wsl/special/gamma>`…
  La forme `.hpp` reste valable. Le dépôt ne contient que des `.hpp` ; CMake engendre à la
  configuration un relais sans extension par en-tête public (`cmake/relays.cmake`), les
  parapluies dans des racines d'inclusion séparées (un fichier et un dossier ne peuvent
  porter le même nom), et les installe sous `include/wsl-relays/`. Vérifié avec CMake 3.28,
  GCC 14, Clang 18 et Apple Clang, par le paquet installé et par FetchContent
  (`tests/package/`).
- Rupture : C++23 exigé partout (dlist, graded, graded_io, elo, special, permutation et
  random descendaient jusqu'à C++20) ; tests compilés une seule fois, en C++23. Décision de
  la revue des interfaces (design/interfaces.md).

### mdarray

- Dépend désormais de `wsl::floating_point_arithmetic`, `wsl::elementary_functions` et
  `wsl::special_functions` (au lieu de `wsl::special`) ; le message de refus d'une fonction
  sans version portable les nomme.

- Rupture : modes renommés (design/interfaces.md, décision 24) : `wsl::reproducible(…)` devient
  `wsl::portable(…)`, `wsl::fast(…)` devient `wsl::deterministic(…)`, le mode par défaut se
  règle par `WSL_PORTABLE` (au lieu de `WSL_MDARRAY_REPRODUCIBLE`). Une fonction de
  l'utilisateur dans une expression portable doit être signée `wsl::assume_portable(f)`,
  sinon refusée à la compilation (décision 25). Le code de mdarray vit dans l'espace de noms
  en ligne du défaut (`wsl::deterministic_approximate`…, décision 26), invisible à l'usage.

- Nouvelle bibliothèque (conception : design/mdarray.md), lot 1 en cours. Positions
  `mdposition<N, IndexType = std::size_t>` et déplacements `mddisplacement<N, DiffType =
  std::ptrdiff_t>` : modèle affine (position − position = déplacement, position ±
  déplacement = position ; `*`, `/`, `%` par un entier sur les déplacements seulement,
  troncature vers zéro), construction à exactement N composantes de tout type entier,
  déduction, conversions depuis `std::array` et `std::span`, décomposition, `first`, `last`,
  `concat`, `filled`, `unit`, ordre lexicographique (`<=>`) et composante par composante
  (`all_less`, `all_less_equal`), normes (`norm1`, `norm_inf`, `norm2_squared`),
  `std::hash`, `std::formatter` (« (2, 1) ») et `operator<<`. Arithmétique entière :
  `div_euclid`, `rem_euclid`. Préconditions vérifiées en débogage (`WSL_ASSERTIONS`) et
  toujours en évaluation constante.
- Étendues, dispositions et vue, aux noms et à la sémantique de `<mdspan>` (C++23),
  disponibles sans `std::mdspan` (GCC 14, Clang 18 avec libstdc++) : `extents`, `dextents`,
  `dims` (C++26), `layout_right`, `layout_left`, `layout_stride`, `default_accessor`,
  `mdspan` et ses guides de déduction ; conversions dans les deux sens avec `std::mdspan`
  là où il existe. Ajouts : `m[p]` pour une `mdposition`, `m.at(…)` (`std::out_of_range`),
  `contains` (y compris `contains(p, d)`), `wrap` (bord périodique) et `clamp` (bord
  recopié). `layout_stride::is_exhaustive()` suit la définition de l'exhaustivité (écart
  documenté avec la formulation par permutation).
- Conteneur `mdarray<T, Extents, Layout, Container>` (P1684) : sémantique de valeur ;
  conteneur par défaut `std::array` quand toutes les étendues sont fixes et la disposition
  exhaustive (aucune allocation, `constexpr` complet), `std::vector` sinon ; construction
  depuis des étendues (éléments initialisés), une valeur, un conteneur, une vue, un autre
  tableau, ou un littéral imbriqué en rang ≥ 2 (`{{1, 2, 3}, {4, 5, 6}}`, étendues
  dynamiques prises au littéral) ; accès de `mdspan`, `to_mdspan()` et conversions en vue,
  `data()`, `container()`, `extract_container()`, parcours à plat `begin()`/`end()`,
  `fill`, `swap`. `equal(a, b)` compare deux tableaux ou vues (`bool`). Des étendues
  entièrement fixes n'occupent plus aucun octet.
- Axes `mdaxis<Id>` : identité par le type, sans copie ; `wsl::axis()`,
  `wsl::axis<"mu">()`, `wsl::axis<"mu", "nu">()`, `wsl::axis<N>()` (un axe distinct à chaque
  appel ; étiquettes en double, groupe vide et déclaration groupée refusés) ; axes
  prédéfinis étiquetés `wsl::axes::i`, `j`, `k`, `l`, `m`, `n`, `p`, `q`, `r`, `s` ;
  `name_of`. Les expressions qui les utilisent viendront ensuite.
- Monde des tableaux entiers : `+`, `-`, `*`, `/`, `%`, comparaisons (des masques, comme
  `std::valarray`), `&&`, `||`, `!` terme à terme, paresseux, sur des opérandes de même forme
  (rangs et étendues fixes vérifiés à la compilation, dynamiques en précondition) ; un
  scalaire se diffuse. Fonctions de `<cmath>` élément par élément (`sqrt`, `exp`, `pow`,
  `hypot`, `atan2`…), `min` et `max` à deux arguments (NaN propagé), `where`,
  `vectorize(f)`. Une expression n'est utilisable que comme temporaire (`auto e = a + b;
  y = e;` refusé avec un message ; `std::move(e)` permis). `mdarray` se construit et
  s'affecte depuis une expression (`mdarray c = a * b + 1;`, `y = x * x;`, `y += x`), avec
  détection de l'aliasing (temporaire si une opérande lit le stockage à d'autres positions).
  Réductions immédiates : `sum` et `prod` (ordre fixé, par paires comme NumPy), `min`,
  `max`, `argmin`, `argmax` (une `mdposition`), `all`, `any`, `count`.
- Monde des axes : `m[i, j]`, `m[1, j]` sur tableaux, vues et expressions de tableaux
  entiers ; le membre de gauche décide (un axe présent à gauche n'est jamais sommé, un axe
  absent est sommé sur la plus petite sous-expression qui contient ses occurrences, dans
  l'ordre fixé par paires) ; diffusion le long des axes de gauche, diagonale (`A[i, i] = 1`,
  `d[i] = A[i, i]`), affectations composées ; scalaires (`double s = x[i] * x[i];`,
  `wsl::value(…)`) ; réducteurs `sum(j)(…)`, `prod`, `min`, `max`, `argmin`, `argmax`,
  `all`, `any`, `count` (calculés tout de suite quand tous leurs axes sont liés) ; axes comme
  valeurs (`1.0 / (i + j + 1)`, `position<T>(i)`), `kronecker(i, j)` ; fonctions de
  `<cmath>`, `min`, `max`, `where` et `vectorize` sur les expressions indicées ; aliasing
  détecté (temporaire). Refus à la compilation, avec message : axe absent à gauche présent
  une seule fois, portée ambiguë autour d'une fonction, axe lié réutilisé, somme de booléens,
  longueur inconnue ou fixe incompatible, `u[i + 1]`, `+i`, `max(i, j)(…)`, expression ou
  cible nommée, tableau entier mêlé à une expression indicée.
- `mdarray<bool>` : tampon contigu au lieu de `std::vector<bool>`.
- Modes de calcul flottant : `wsl::fast(…)` (fusion en fma permise, `<cmath>`) et
  `wsl::reproducible(…)` (aucun produit fusionné, fonctions de `wsl::special` : mêmes bits
  sur toute plateforme et avec toutes les options sauf `-ffast-math`, et calcul possible à
  la compilation) ; une fonction non couverte par `wsl::special` (`tanh`, `asin`…) est une
  erreur de compilation en mode reproductible. Mode des instructions non marquées : option
  CMake `WSL_LIBRARIES_MDARRAY_REPRODUCIBLE` (rapide par défaut). `wsl::mdarray` dépend
  désormais de `wsl::special`.
- Performance : accès direct au stockage quand toutes les opérandes sont contiguës en ligne
  majeure ; positions par compteur à roues (sans division) dans le monde des axes et les
  réductions ; fusion en fma permise en mode rapide (Clang). Banc d'essai :
  `tools/mdarray/benchmark.sh`.
- Performance du monde des axes : accès à pas fixe. Une instruction qui ne lit que des vues
  à pas (layout_right, layout_left, layout_stride) est compilée en un plan construit une
  fois (pointeur, décalage et pas par feuille), sommes imbriquées comprises ; mêmes bits
  qu'avant. Produit matriciel 1,9 → 0,8 fois la boucle à la main, matrice × vecteur
  1,0 → 0,4, champ gₚᵢⱼ vₚᵢ vₚⱼ 2,3 → 1,0 (composantes de longueur statique).
- Performance : avec Clang sur une cible AVX2, une instruction qui lit à pas non unité le
  long de l'axe intérieur du membre de gauche n'est plus vectorisée par des lectures
  dispersées (gather), plus lentes que la boucle scalaire : champ gₚᵢⱼ vₚᵢ vₚⱼ 19 → 3,4 ns
  par point.
- Performance : les boucles d'affectation en place sont marquées sans dépendance entre
  itérations (le contrôle d'alias I12 le garantit) ; `y = a * x + y` et
  `y[i] = a * x[i] + y[i]` sont vectorisées sans test de chevauchement (1,5 → 1,0 fois la
  boucle à la main).
- Performance : une instruction avec somme, contiguë le long de l'axe intérieur du membre
  de gauche, calcule 8 éléments voisins côte à côte, chacun dans son ordre propre (mêmes
  bits) : produit matriciel 0,84 → 0,19 ns par terme.
- Performance du mode reproductible : barrière contre la fusion en fma posée sur un
  registre vectoriel entier pour les paquets de 8 termes (voies, sommes le long d'un axe),
  au lieu d'un registre scalaire par produit : produit matriciel 0,63 → 0,20 ns par terme,
  produit scalaire 0,66 → 0,43 ; mêmes bits. De même pour les tableaux entiers (boucle
  directe et `sum`) : `y = a * x + y` reproductible 1,5 → 1,1 fois la boucle à la main.
- Performance : les voies parcourent les paquets de colonnes à l'extérieur (le paquet reste
  dans le cache) : produit 1024³ 0,60 → 0,37 ns par terme. Banc d'essai : noyau 9
  (produit 1024³).
- Performance : découpage du cache le long de l'axe sommé (plus de 128 termes), tranche
  par tranche de la somme par paires puis combinaison selon son arbre (mêmes bits) :
  produit 1000³ 0,25 → 0,19 ns par terme ; recopie des opérandes qui ne dépendent que des
  axes sommé et intérieur (B[j, k]) dans un tampon contigu : produit 1024³ 0,37 → 0,18.
  Sommes le long de plusieurs axes : même découpage (indice aplati), positions par compteur
  à roues, somme aplatie quand les pas sont cohérents (g[p, i, j] t[i, j, k]) : contraction
  sur deux axes 0,91 → 0,28 ns par terme. Banc d'essai : noyau 10.
- Performance du mode reproductible : les instructions du monde des axes sans somme qui
  contiennent un produit passent aussi par paquets (`y[i] = a * x[i] + y[i]` : 1,4 → 1,1
  fois la boucle à la main).

### elo

- Rupture : espace `wsl::elo` (noms trop génériques dans `wsl::`) ; `elo_from_score` →
  `from_score`, `score_from_elo` → `to_score`, `signed_elo` → `format_signed`,
  `estimate_elo` → `pairwise`, une seule structure `rating {elo, low, high}` (au lieu de
  `elo_estimate` et `rating`). Bilans incohérents et `samples < 40` : `std::invalid_argument`
  (au lieu d'`assert`, sans effet en Release). Rééchantillonnage par `<random>` inchangé.

### array2d

- Rupture : `extent(i)` et `rank()` (comme `std::mdspan`) remplacent `row_count()` et
  `column_count()` (décision 6 : conventions communes avec `square_matrix`). Commentaire
  d'en-tête (exemple vérifié), message d'exception préfixé `wsl::array2d`, espaces après
  `if`/`for`.

### graded, graded_io

- Rupture (interne) : aides internes dans `wsl::detail::graded` (au lieu de `wsl::detail`,
  partagé). Gardes `#pragma once` ; commentaires accentués.

### permutation (nouvelle)
- `wsl::permutation` : construction vérifiée (images, cycles), composition `s * t` (s∘t),
  inverse, puissances, cycles canoniques, type de cycles, points fixes, signature,
  inversions en O(n log n), rang lexicographique (n <= 20), `permute`, `constexpr`.

- Style : espaces après `if`/`for` (aligné sur le dépôt).

### dlist

- Rupture (mineure) : concept `wsl::streamable` déplacé dans `wsl::detail::dlist` ;
  messages d'exception en français. Commentaire d'en-tête (exemple vérifié), style des
  membres (`x_`) et des paramètres de modèle (`is_const`) alignés sur le reste du dépôt.
- Correction : `erase(const_iterator)` et `erase(first, last)` ne compilaient pas.
- `position(it)` : position absolue d'un élément (jusqu'ici lisible seulement par `dump`).
- Recherche de nœud, effacement et `extract` en un seul parcours (O(n) au lieu de O(n²)).

### progress
- Style : espaces après `if`/`for` (aligné sur le dépôt).
- Correction : le calcul des tranches de 5 % débordait pour `done` > 2⁵⁹.

### random (nouvelle)
- Rupture : tout wsl::random passe dans l'espace de noms `wsl::random` (lois, processus,
  objets combinatoires, moteurs, primitives : `wsl::random::normal`, `wsl::random::xoshiro256pp`…),
  ses internes dans `wsl::random::detail` (plus de `wsl::detail` partagé avec graded). Les
  appels non qualifiés (`pdf(X, x)`, `sample(X, g)`) restent trouvés par ADL. Alias conseillé :
  `namespace wr = wsl::random;`.
- Objets-fonctions `wsl::random::pdf`, `log_pdf`, `pmf`, `log_pmf`, `density`, `log_density`,
  `cdf`, `ccdf`, `quantile`, `cquantile`, `sample`, `mean`, `variance`, `skewness`,
  `excess_kurtosis`, `entropy`, `median`, `mode`, `support` : appel qualifié et passage en
  argument (`std::bind_front(wr::pdf, X)`) ; ils prennent le membre de la loi, sinon la
  fonction trouvée par ADL. Densité unique (dérivée de Radon–Nikodym) et mesures de
  référence `lebesgue`, `counting`, `surface` (`reference_measure_t<L>`). Vue paresseuse
  `samples(X, g)`. Rupture : `sample(X, g, fast)` non qualifié pour une loi sans variante
  rapide ne compile plus (`wr::sample(X, g, wr::fast)`).
- Rupture : opérations des lois en membres (`X.pdf(x)`, `X.cdf(x)`, `X.quantile(p)`,
  `X.sample(g)`…) au lieu de fonctions amies : `pdf(X, x)` non qualifié ne compile plus,
  `wsl::random::pdf(X, x)` (objet-fonction) le remplace. Toutes les lois héritent de
  `law_interface` : `X(g)`, `X(g, wr::fast)`, `X(n, g)` (vecteur de n tirages, mêmes valeurs
  et même consommation que n appels `X(g)`), `X.density(x)`, `X.log_density(x)`.
- Rupture : moteur en dernier argument pour les primitives, comme dans la norme :
  `uniform_below(n, g)`, `uniform_int(a, b, g)`, `bernoulli_trial(p, g)`,
  `bernoulli_trial(num, den, g)` (`random_bits(g)`, `uniform_real<T>(g)` et `shuffle(range, g)`
  inchangés). Mêmes tirages.
- Rupture : plus d'opérateurs arithmétiques sur les lois (réservés aux futures variables
  aléatoires) ; noms de la théorie de la mesure : `affine(P, {.scale, .shift})` remplace
  `a * X + b`, `-X`, `X / a` ; `convolution(P, Q)` remplace `X + Y` (type
  `convolution_law`, ex-`independent_sum` ; différence par `convolution(P, affine(Q,
  {.scale = -1}))`) ; `product_measure(P, Q, …)` remplace `independent` ;
  `truncate(P, {.lower, .upper})`, bornes nommées et facultatives, remplace
  `truncate(X, a, b)`. En-têtes `convolution.hpp` et `product_measure.hpp` (ex-`sum.hpp`,
  `independent.hpp`). Mêmes résultats.
- Rupture : vocabulaire des paramètres (design/interfaces.md, décision 2b). Renommés :
  normale `.sd` → `.stddev` ; log-normale `.mu`, `.sigma` → `.log_mean`, `.log_stddev` ;
  gaussienne discrète `.mu`, `.sigma` → `.location`, `.scale` ; von Mises `.mu`, `.kappa` →
  `.location`, `.concentration` (von Mises–Fisher : `.concentration`) ; uniformes, arc
  sinus, triangulaire `.low`, `.high` → `.lower`, `.upper` ; composition et partition
  d'entier `.n` → `.total` ; arbre binaire `.nodes` → `.vertices`. Accesseurs renommés de
  même (`stddev()`, `lower()`, `upper()`, `concentration()`… ; hypergéométrique `lower()`,
  `upper()`). Ordre des champs position → échelle → formes : gamma `{.rate | .scale,
  .shape}`, Erlang `{.rate, .shape}`, Weibull `{.scale, .shape}`, Fréchet `{.location,
  .scale, .shape}`, stable `{.location, .scale, .alpha, .beta}`, Student multivariée
  `{.location, .scale, .degrees_of_freedom}`, Wishart `{.scale, .degrees_of_freedom}`.
  Valeurs par défaut position 0, échelle 1 (Cauchy, Gumbel, Laplace, logistique, Rayleigh,
  Weibull, Pareto, Fréchet, stable, gaussienne discrète, von Mises, uniforme sur [0, 1]) ;
  constructeurs par défaut pour les lois standard (`normal()`, `exponential()`, `uniform()`,
  `cauchy()`…). Mêmes tirages et mêmes valeurs.
- `param()` et `param_type` sur les 61 lois à structure de paramètres : `L(X.param()) == X`
  (gamma, à deux paramétrisations, attend la forme canonique). Loi bêta : pas d'accesseur
  `beta()` (nom de la classe), `B.param().alpha` et `B.param().beta`.
- Correction : `operator==` de `geometric` était implicitement supprimé (membre
  double-double sans égalité) ; il compare désormais `p`.
- Constantes indéfinies (décision 3b) : +∞ quand l'intégrale diverge vers +∞, NaN quand elle
  n'a pas de sens. Corrigés : moyenne de Fisher pour d₂ <= 2 (+∞, NaN avant) ; asymétrie et
  kurtosis +∞ quand la variance est finie et le moment d'ordre 3 ou 4 infini (Pareto,
  Fisher ; NaN avant) ; variance NaN quand la moyenne n'est pas finie (Pareto et Fréchet
  α <= 1, stable α <= 1 ; +∞ avant) ; moyenne stable ±∞ pour α < 1, β = ±1 ; moyenne de
  Wishart inverse pour n <= p + 1 : +∞ sur la diagonale, NaN ailleurs ; asymétrie et
  kurtosis NaN pour les lois dégénérées (binomiale p ∈ {0, 1} ou n = 0, géométrique et
  binomiale négative p = 1, uniforme discrète a = b ; ±∞ ou 0 avant).
- Types des constantes (décision 3a) : entropie en T pour von Mises et les lois continues
  multivariées (double avant) ; `product_measure` : type commun des composantes. Médianes
  `noexcept` (géométrique, inverse gaussienne, stable).
- Moteurs complets au sens de *RandomNumberEngine* : `E()` (non explicite), `E(q)` et
  `seed(q)` depuis une *SeedSequence* (mots de 32 bits assemblés deux à deux, poids faible
  d'abord, comme `mt19937_64` ; xoshiro : état nul remplacé par celui de `seed(0)`),
  `seed()`, `os << e` et `is >> e` (décimal ; lecture invalide : moteur intact, `failbit`).
  `philox4x64::discard` en O(1) (compteur + n/4 ; il avançait bloc par bloc).
- Rupture : `square_matrix` suit les conventions d'`array2d` (décision 6) : accès `m[i, j]`
  (au lieu de `m(i, j)`), dimensions `extent(i)` et `rank()` ; `size()`, qui rendait la
  dimension n et non le nombre d'éléments, est retiré (plutôt que de changer de sens).
  Dans `assert`, `m[i, j]` demande des parenthèses doubles (virgule de macro).
- Variables aléatoires, lot 1a (design/variables.md, décisions V1 à V6) : `wr::variable X{P}`
  (identité unique, copies partagées, `independent_copy()`), expressions `+ − × ÷` avec
  variables et scalaires, évaluation couplée (`(X − X)(g) == 0` ; chaque variable de base
  tirée une fois par ω, par identifiant croissant), `wr::evaluate(g, X, Y, …)` sur un même
  ω, `wr::E`, `wr::Var`, `wr::Cov` par linéarité (coefficients regroupés : Var(X + X) =
  4 Var X).
- Variables aléatoires, lot 1b (V3) : une combinaison affine Σ aᵢ Xᵢ + b de variables à
  tirage paresseux (normale, exponentielle, Laplace, uniforme) est l'arrondi correct de sa
  valeur exacte, coefficients regroupés par identifiant, divisions par des constantes
  exactes (`(X + X) / 2`, `2 * X − X`, `(3 * X + 1 − 1) / 3` rendent X au bit près) ; réels
  paresseux partagés par toutes les expressions d'un même ω (`lazy_sum::add_shared`).
  Ailleurs (produits, autres lois, coefficient non représentable), calcul flottant sur des
  valeurs tirées exactement ; `Z(g, wr::fast)` : calcul flottant sur tirages rapides.
- Variables aléatoires, lot 1c (V4) : `wr::law(X)` (la loi de X) et `wr::law(Z)`
  (`expression_law`) : tirage de Z, moyenne, variance, asymétrie et kurtosis par les
  cumulants ; `family()` : loi exacte pour une famille close (normale, Cauchy ; gamma de
  même intensité à coefficients positifs), résolue à l'exécution ; ses fonctions sont
  celles de l'expression, NaN sans identité (règle 3b).
- Correction (lot 1b) : le produit de deux variables et les constantes (E, Var, Cov,
  cumulants) passent par `fmul` : sous `-ffp-contract=fast`, la contraction en fma changeait
  les valeurs (CI FMA).
- Variables aléatoires, lot 1d : `wr::apply(f, X, …)` ; fonctions `exp`, `log`, `sqrt`,
  `cbrt`, `expm1`, `log1p`, `atan`, `erf` (bijections monotones déclarées), `sin`, `cos`,
  `tan`, `abs`, `pow`, `hypot`, `atan2`, `min`, `max` (wsl::special) ; `wr::law(f(X))` :
  mesure image de la loi de X (`pushforward`).
- Variables aléatoires, lot 2 : événements (comparaisons, `&&`, `||`, `!`), décidés
  exactement pour les comparaisons affines ; `wr::P(A)` exacte (seuils, comparaisons de loi
  connue, événements indépendants), NaN ailleurs ; `wr::given(Z, A)` (loi conditionnelle, par
  rejet ; loi tronquée ou loi de Z quand c'est une identité).
- Skellam : `skellam({.mean1, .mean2})` (différence de deux Poisson indépendantes) : masse,
  log-masse, répartition, survie, asymétrie, kurtosis sous 0,51 ulp (masse par
  `log_cyl_bessel_i`, corrigée au premier ordre de l'arrondi de z = 2√(μ₁μ₂) ; queues sommées
  en double-double), quantiles exacts, tirage N₁ − N₂.
- Rice : `rice({.scale = 1, .noncentrality})` : densité, log-densité, répartition, survie
  (séries de Marcum à termes positifs), quantiles, moyenne, variance sous 0,51 ulp ;
  ν = 0 délégué à `rayleigh` ; tirage hypot(ν + σZ₁, σZ₂).
- Correction : survies sous-normales (erfc(y)/2 pour 27 <= y < 27,25) rendues nulles, pour
  `stable` (α = 2) et `skew_normal`.
- Correction : quantiles de `inverse_gaussian` faux de quelques ulp dans les queues des lois
  très concentrées (λ/μ grand) : finition entre deux doubles voisins.
- Références de précision des lois : une famille par module de `tools/random/references/`,
  engendrée séparément par CMake ; seules les familles modifiées sont recalculées.
- Zipf (finie) : `zipf({.size, .exponent})` sur {1, …, N} : masse, log-masse, répartition,
  survie, moyenne, variance sous 0,51 ulp (Euler–Maclaurin en double-double au-delà de
  max(64, 8|p|)), quantiles exacts, tirage par rejet par inversion (Hörmann et Derflinger).
- Correction : quantile de `geometric` pour u sous-normal (t = log(1 − u)/log(1 − p) sous-dépassait,
  ⌈0⌉ − 1 rendait le plus grand entier au lieu de 0).
- Variables aléatoires, lot 3 : composantes `V[i]` (couplées), E, Var, Cov avec la matrice de
  covariance, famille gaussienne (normales et composantes de vecteurs gaussiens) ;
  `multivariate_normal` et la grille de `brownian_motion` se déclarent gaussiennes, la grille
  gagne `mean()` et `covariance()`.
- Documentation (design/random.md) réalignée sur l'interface : §1 à §7 décrivent l'interface
  actuelle (concept de loi, uniformes, exactitude, paramètres exacts), exemples et noms de
  paramètres des tableaux à jour, §14 sur l'interface réelle des processus (exemples
  compilés), état des points du §15 ; README à jour.
- Intensités rationnelles exactes (décision 5 révisée) : gamma, exponentielle et Erlang
  stockent λ = P/Q·2ᵉ réduite ; `.rate` ou `.scale` (double, ou `wr::ratio(a, b)`), exactes
  toutes deux, aucune des deux : λ = 1. `==` est l'égalité en loi
  (`gamma({.rate = 2})` == `gamma({.scale = 0.5})`), `param()` rend la forme lisible
  (`.rate` ou `.scale` en double si possible, sinon `ratio`). Tirage exact pour toute
  intensité rationnelle (V·Q·2⁻ᵉ/P). Rupture : `gamma::shape_rate` et `shape_scale`
  remplacés par `gamma::parameters` ; `exponential({.scale})` ajouté ; `c·X` d'une gamma
  ou d'une exponentielle garde λ/c exact (arrondi avant). Voies rapides inchangées quand
  λ ou 1/λ est un double : mêmes valeurs et mêmes tirages.
- Normale à variance exacte (décision 5, N4) : `{.mean, .stddev}` ou `{.mean, .variance}`
  (aucun : σ = 1) ; forme canonique la variance exacte (σ² en double-double), `==` égalité en
  loi (`{.variance = 4}` == `{.stddev = 2}`). Si √v n'est pas un double : fonctions avec σ = √v
  en double-double, tirage exact de μ ± √v·V par comparaison des carrés (sans calculer √v),
  avec voie rapide certaine (176 ns contre 136 ns pour σ double). Identités de l'algèbre :
  variances additionnées (convolution) et multipliées par a² (image affine), à 2⁻¹⁰⁶ près
  (σ arrondis avant). Sommes exactes (marche aléatoire, Poisson composé) : un groupe de
  termes c √v V par somme, décidé par comparaison de P² et v B² ; une somme mêlant deux
  variances à racines irrationnelles différentes lève `std::domain_error`. Voie rapide
  inchangée quand σ est un double : mêmes valeurs et mêmes tirages.
- Moteurs `splitmix64`, `xoshiro256pp` (sauts de 2^128 et 2^192), `pcg64` (PCG XSL RR
  128/64, avance en O(log n)), `philox4x64` (à compteur) : `std::uniform_random_bit_generator`,
  `constexpr`, sorties vérifiées contre NumPy et, pour les sauts de xoshiro, par
  matrices sur GF(2).
- `random_bits`, `uniform_below` (Lemire), `uniform_int`, `uniform_real` (exact : chaque
  flottant de [0, 1) avec exactement sa probabilité, sous-normaux compris),
  `uniform_real_fast`, `bernoulli_trial` (p flottant ou rationnel, exacte), `shuffle`
  (Fisher–Yates), pour tout générateur standard.

- Concept de loi (`probability_law`, `has_mean`, `has_cdf`…), tirage `sample(X, g)` et
  `sample(X, g, wsl::fast)`, adaptateur `as_distribution` vers `<random>`.
- Lois `uniform<T>`, `discrete_uniform<I>`, `bernoulli` : constantes, densité ou masse,
  répartition, survie, quantile (exact pour la loi discrète), tirage.
- La primitive `bernoulli(g, p)` devient `bernoulli_trial(g, p)`.
- Lois `exponential<T>` (`{.rate}`) et `normal<T>` (`{.mean, .sd}`) : tirage **exact**
  (valeur tirée exactement selon la loi puis arrondie au plus proche, réels paresseux),
  tirage rapide `wsl::fast` (inversion ; ziggourat), densité, log-densité, répartition,
  survie, quantile mesurés sous 0,502 ulp contre mpmath.
- Lois `geometric<I>` (`{.p}`, échecs avant le premier succès), `poisson<I>` (`{.mean}`),
  `binomial<I>` (`{.trials, .p}`) : masses et log-masses sous 0,501 ulp (décomposition de
  Loader), répartition, survie et quantile exact de la géométrique ; tirages bit-exacts
  (inversion, PTRS, BTRS).
- Lois `gamma<T>` (`{.shape, .rate}` ou `{.shape, .scale}`) et `beta<T>` (`{.alpha, .beta}`) :
  densités et log-densités sous 0,501 ulp, moments, tirages bit-exacts (Marsaglia–Tsang).
- Exponentielle à argument double-double et erreur de Stirling plus précises : quelques
  résultats des fonctions des lois changent d'un ulp (empreintes des fonctions mises à jour).
- Répartitions, survies et quantiles de `poisson`, `binomial` (quantiles exacts), `gamma`,
  `beta` ; entropies de `gamma` et `beta` : tout sous 0,5 ulp, arrondi correct à 100 % des
  points mesurés.
- Lois `chi_squared`, `student_t`, `lognormal`, `cauchy` : densité, log-densité, répartition,
  survie, quantile, moments (là où ils existent), entropie, tirage ; tout sous 0,5 ulp.
- Lois `fisher_f`, `weibull`, `laplace` (tirage exact), `logistic`, `pareto` : densité,
  log-densité, répartition, survie, quantile, moments, entropie, tirage ; tout sous 0,5 ulp.
- `scale_by_power_of_two` (wsl::special, détail) accepte tout exposant.
- `cquantile(X, q)` (quantile de survie, sans former 1 − q) pour les quatorze lois
  continues, sous 0,5 ulp ; concept `has_cquantile`.
- Algèbre des lois, lot 1 : image affine (`a * X + b`, `-X`, `X / a`, `wsl::affine`), les
  familles fermées gardant leur type (normale, Cauchy, Laplace, logistique, uniforme) ou
  leurs fonctions (exponentielle, gamma, Weibull, Pareto, log-normale) ;
  `wsl::truncate(X, a, b)` ; `wsl::mixture(wsl::weighted(w, X)…)`, tirage exact si les
  composantes le sont. Erreurs de composition mesurées (design/random.md §10).
- Algèbre des lois, lot 2 : sommes indépendantes `X + Y`, `X - Y` (identités normale,
  Cauchy, Poisson, χ² ; gamma de même intensité, exponentielles, binomiales de même p ;
  cumulants ; convolution exacte des lois discrètes), loi jointe `wsl::independent`,
  image `wsl::pushforward(X, f)` (bijections monotones `wsl::increasing`,
  `wsl::decreasing`) ; `gamma::has_rate`.
- Lois multivariées, lot 1 : `dirichlet`, `multinomial`, `multivariate_normal`,
  `uniform_sphere`, `uniform_ball`, en dimension fixe ou `wsl::dynamic` ;
  `wsl::square_matrix`. Densités et masses en logarithme double-double, moments,
  covariances, entropies, marginales.
- Objets combinatoires, lot 1, tirages exacts : `uniform_permutation`, `ewens`,
  `mallows` (valeurs `wsl::permutation`), `uniform_subset`, `bernoulli_subset`,
  `uniform_combination`, `uniform_word`, `uniform_integer_partition` ; masses en
  logarithme double-double. Choix exacts à poids flottants (`detail::choose`,
  `detail::fraction`). `wsl::random` dépend désormais de `wsl::permutation`.
- Le support devient facultatif dans le concept de loi (`has_support`).
- Processus, lot 2 (temps continu, exacts point par point) : `detail::lazy_sum` (sommes
  de réels paresseux arrondies correctement), `brownian_motion`, `brownian_bridge`,
  `ornstein_uhlenbeck`, `geometric_brownian_motion`, `poisson_process`,
  `inhomogeneous_poisson_process`, `compound_poisson`, `continuous_markov_chain` ;
  `random_walk` à pas réels ; variantes `wsl::fast`.
- Processus, lot 1 (temps discret, tirages exacts) : vue paresseuse `trajectory(P, g)`
  (`std::ranges`, valeurs tirées à la lecture), concept `stochastic_process` ;
  `categorical` (alias de Walker–Vose exact), `rademacher`, `random_walk`,
  `markov_chain` (`at`, `stationary`, `steps`), `polya_urn`, `dirichlet_multinomial`,
  `chinese_restaurant` (Pitman–Yor), `ewens_partition`.
- Objets combinatoires, lot 2, tirages exacts : `erdos_renyi`, `uniform_graph`,
  `barabasi_albert`, `random_regular_graph`, `uniform_tree` (Cayley, Prüfer),
  `uniform_binary_tree` (Rémy), `uniform_set_partition`, `uniform_composition` ;
  `wsl::edge_list`, `wsl::binary_tree`.
- Lois `von_mises` (cercle) et `von_mises_fisher` (sphère, dimension fixe ou dynamique) :
  densités, longueurs résultantes, entropies sous 0,5 ulp ; tirages de Best–Fisher et Wood.
- Lois multivariées, lot 2 : `multivariate_student_t`, `wishart`, `inverse_wishart`,
  `haar_orthogonal`, `haar_unitary`, `goe`, `gue` (valeurs `wsl::square_matrix`, réelles
  ou `std::complex`, produits complexes protégés de la contraction).
- `ccdf`, `pdf`, `log_pdf` de Cauchy justes au-delà de |z| = 2⁶⁰⁰ (rendaient 0 ou −∞) ;
  log-densités de Laplace et de la logistique de même.
- Variance de la normale et du χ², tirage gamma par l'échelle : produits rendus protégés
  de la contraction (GCC les fusionnait avec l'addition de l'appelant ; mêmes bits sans
  contraction).
- `exp_scaled` (wsl::special, détail) rend une paire normalisée (précision des
  exponentielles enchaînées).
- Compléments au catalogue : `gumbel<T>` (`{.location, .scale}`), `frechet<T>`
  (`{.shape, .scale, .location}`), `rayleigh<T>` (`{.scale}`), `triangular<T>`
  (`{.low, .mode, .high}`), `arcsine<T>` (`{.low, .high}`) : densité, log-densité,
  répartition, survie, quantile et quantile de survie sous 0,5 ulp contre mpmath,
  moments et entropie ; tirages bit-exacts. `erlang<T>` (`{.shape}` entier, `{.rate}`) :
  fonctions de la gamma, tirage **exact** (somme paresseuse de k exponentielles exactes).
- `inverse_gaussian<T>` (`{.mean, .shape}`) : densité, log-densité, répartition, survie
  (rapport de Mills à 2⁻⁸⁵, série de Taylor quand la survie se compense), quantiles par
  Newton à résidu précis, moments ; tirage bit-exact (Michael, Schucany et Haas).
- `von_mises` : répartition, survie, quantile et quantile de survie (intégrale de la queue
  par Gauss–Legendre par morceaux, quantiles par Newton sur la plus petite part).
- `negative_binomial<I>` (`{.successes, .p}`, r réel) et `hypergeometric<I>`
  (`{.population, .successes, .draws}`) : masses, répartitions sous 0,5 ulp, quantiles
  exacts, moments ; tirages bit-exacts.
- `beta_binomial<I>` (`{.trials, .alpha, .beta}`), `logarithmic<I>` (`{.p}`),
  `discrete_gaussian<I>` (`{.mu, .sigma}`) : masses, répartitions et moments sous 0,5 ulp,
  quantiles exacts ; tirages bit-exacts.
- `skew_normal<T>` (`{.location, .scale, .shape}`) : densité, répartition, survie, quantiles
  et moments sous 0,5 ulp (queue courte intégrée directement) ; tirage bit-exact.
- `stable<T>` (`{.alpha, .beta, .scale, .location}`, paramétrisation S1) : densité,
  répartition et survie sous 0,5 ulp (intégrales de Nolan en double-double, toujours en
  sommes positives), quantiles par Newton ; tirage de Chambers–Mallows–Stuck, bit-exact.
- Interne : aides regroupées dans `detail/arithmetic.hpp` (compléments à l'échelle et en
  double-double), `detail/trigonometry.hpp`, `detail/quadrature.hpp` (Gauss–Legendre) et
  `detail/gaussian.hpp` ; doublons supprimés (trois opposés, deux sommes et deux différences
  à l'échelle, trois `exp_of`…) ; stable.hpp n'inclut plus skew_normal.hpp ni von_mises.hpp.
  Aucun résultat ne change (empreintes identiques).
- Interne : un seul solveur de quantiles (`detail/root.hpp` : Newton sur log de la plus
  petite part, encadré, deux pas à résidu précis) pour inverse_gaussian, von_mises,
  skew_normal et stable, et une seule marche d'intégration par morceaux
  (`march_integral`, detail/quadrature.hpp) pour von_mises, skew_normal et stable ; environ
  210 lignes de moins. Précision inchangée (sous 0,5 ulp), empreintes identiques.
- Variance de Weibull et lgamma(1 + ε) mis en commun (`detail/gamma_moments.hpp`, ε
  négatif accepté pour Fréchet) : mêmes bits.

### exact_random (retirée)
- Remplacée par `wsl::random` : `uniform_below(g, n)` (exact, tout générateur, plus
  rapide), `shuffle(range, g)`, et les moteurs initialisés à volonté. Rupture : l'ordre
  des arguments et les suites tirées changent.

### cpp-init (outil)
- Preset release des nouveaux projets en `-march=native` sur x86-64 (fma, AVX2…).

### special (nouvelle)
- Arguments entiers ou mêlés (entiers, `float`, `double`) pour toutes les fonctions à
  plusieurs arguments (`hypot`, `atan2`, `beta`, `lbeta`, `ibeta`, `ibetac`, `ibeta_inv`,
  `ibetac_inv`, `gamma_p`, `gamma_q` et inverses, `cyl_bessel_i`) et entiers pour `erf_inv`,
  `erfc_inv`, calculés en `double` comme `<cmath>` ; `long double` supprimé partout
  (`digamma` et ces fonctions compris). Règle de nommage écrite (special.md §3).
- `cyl_bessel_i(ν, x)` (Bessel modifiée I_ν, float et double) : série, Hankel, Debye
  (polynômes engendrés exactement) ; 0,4993 ulp mesurée, arrondi correct partout.
- `wsl::special::exp` et `wsl::special::log`, en `float` et en `double` : même
  résultat au bit près sur toute plateforme, quelles que soient les options de
  compilation du projet (fma, `-ffp-contract=fast`), et `constexpr`. Erreur
  maximale mesurée 0,504 ulp (`exp` double), 0,500 ulp (les autres).
- `log` en double environ 30 % plus rapide qu'à sa première écriture (même précision).
- `exp2`, `expm1`, `log2`, `log10`, `log1p` (float, double), mêmes garanties ; erreur
  maximale mesurée de 0,499 à 0,502 ulp. `exp2(n)`, `log2(2ⁿ)` et `log10(10ⁿ)` exacts.
- `pow` (float, double, arguments mixtes comme `<cmath>`), mêmes garanties ; erreur
  maximale mesurée 0,502 ulp ; cas à part identiques à `<cmath>` (Annexe F de C).
- `sin`, `cos`, `tan`, `atan`, `atan2` (float, double), mêmes garanties, arguments
  immenses compris (réduction de Payne–Hanek exacte) ; erreur maximale mesurée 0,500 ulp,
  100 % d'arrondis corrects sur les échantillons. Encore 3,5 à 5 fois plus lents que la
  libm d'Apple.
- `sqrt` (arrondi correct, évaluable à la compilation), `cbrt`, `hypot` (float,
  double) ; erreur maximale mesurée 0,500 ulp, 100 % d'arrondis corrects.
- `erf`, `erfc` (float, double), mêmes garanties, `erfc` sous-normaux compris ; erreur
  maximale mesurée 0,500 ulp (`erf`), 0,503 ulp (`erfc`).
- `lgamma`, `tgamma` (float, double), mêmes garanties ; erreur maximale mesurée
  0,500 ulp (`lgamma`, x > 0) et 0,507 ulp (`tgamma`). Pour x < 0 près des zéros de
  lgamma, erreur bornée à 2⁻⁵⁸ en valeur absolue seulement (voir design/special.md).
- `erf_inv`, `erfc_inv` (float, double), mêmes garanties, `erfc_inv` jusqu'à 2⁻¹⁰⁷⁴ ;
  erreur maximale mesurée 0,502 et 0,506 ulp. `erf` et `erfc` affinées pour leur servir
  de résidu (mêmes précisions mesurées, bits changés pour quelques arguments).
- Produits exacts par fma quand la cible en a une (ARM64, x86-64 avec `-mfma` ou
  `-march=x86-64-v3`…) : 10 à 28 % plus rapide selon la fonction, **mêmes bits** que sans
  fma. `WSL_SPECIAL_NO_FMA` pour s'en passer.
- `digamma` (float, double) : erreur maximale mesurée 0,500 ulp pour x > 0 ; pour x < 0,
  0,51 ulp ou 2⁻⁶² en valeur absolue près des zéros (réflexion).
- `gamma_p`, `gamma_q` (gamma incomplètes régularisées, float et double) : erreur maximale
  mesurée 0,500 ulp, arrondi correct sur 100 % des points ; chacune précise même
  minuscule (Temme pour a >= 50 près de x = a, série, fraction continue, série en a pour
  les petits a). Domaine complet : a et x jusqu'à DBL_MAX (P + Q = 1 et croissance
  vérifiées au-delà des références).
- `gamma_p_inv`, `gamma_q_inv` (float, double) : erreur maximale mesurée 0,500 ulp,
  arrondi correct sur 100 % des points (Newton encadré en double-double sur le côté
  minoritaire ; queue basse des petits a en logarithme).
- `beta`, `lbeta`, `ibeta`, `ibetac` (bêta incomplète régularisée et complément, float et
  double) : erreur maximale mesurée 0,500 ulp, arrondi correct sur 100 % des points, chacune
  précise même minuscule (formule propre aux petits paramètres).
- `ibeta_inv`, `ibetac_inv` (float, double) : erreur maximale mesurée 0,500 ulp, arrondi
  correct sur 100 % des points. Phase 4 terminée.
- Garantie bit-exacte renforcée face à GCC : les produits rendus (`return y · 2^e`) et les
  `x + x` des chemins NaN ne peuvent plus être fusionnés avec une addition de l'appelant
  après intégration (`1 + exp(x)`…). Aucun résultat ne change ; le contrôle anti-fma
  essaie désormais `1 + f(x)` pour chaque fonction.
- Constantes double-double internes (`detail/extended.hpp`) pour les lois de Gumbel et de
  Rayleigh (√(π/2), (4 − π)/2, √(2 log 2), asymétries), vérifiées contre mpmath.

## [0.1.0] — 2026-11-16

Première version : regroupement des bibliothèques existantes.

### array2d
- Reprise de cpp-array2d, inchangée.

### dlist
- Reprise de cpp-container-distance-list.
- Retrait des alias `offset` et `position`, qui renvoyaient à un `index`
  supprimé (remplacé par `graded` / `index_jet`) et empêchaient la compilation.

### graded, graded_io
- Reprise de cpp-container-distance-list ; `graded-io.hpp` devient `graded_io.hpp`.
- `operator<=>` entre arités ou types différents passe par la comparaison
  synthétisée de la norme (comme `std::pair`) : `jet<int> <=> jet<unsigned>`
  compile désormais et rend un `std::weak_ordering`.

### exact_random
- Reprise de cpp-sudoku, rendue autonome (type `wsl::int128`) et en en-tête seul.

### elo, progress
- Reprise de cpp-traversal, namespace `wsl`.

[Non publié]: https://github.com/wills31415/cpp-libraries/compare/v0.6.0...HEAD
[0.6.0]: https://github.com/wills31415/cpp-libraries/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/wills31415/cpp-libraries/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/wills31415/cpp-libraries/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/wills31415/cpp-libraries/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/wills31415/cpp-libraries/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/wills31415/cpp-libraries/releases/tag/v0.1.0
