# sets

Les ensembles (design/interfaces.md, décision 76). Pour l'instant, le strict nécessaire aux supports
des lois et aux domaines des fonctions ; la bibliothèque des ensembles grandira autour.

## `wsl::sets::interval<T>`

L'intervalle {x : a ≤ x ≤ b}, une **partie** de l'ensemble que `T` représente : ℝ pour `float`,
`double` et `wsl::real` (`number_set_v`, décision 59), ℤ pour les entiers, ℚ pour `wsl::rational`,
`T` lui-même sinon (`bool`). Ce n'est pas un nombre : pour calculer avec un réel encadré, voir
[`wsl::certified`](../numbers/README.md).

```cpp
namespace sets = wsl::sets;
sets::interval<double> I(0, 1);                    // [0, 1]
sets::interval<double>(sets::open(0), 1);          // ]0, 1]
sets::interval<double>(0, wsl::infinity);          // [0, +∞[
sets::interval<int>(sets::open(0), 3);             // ]0, 3] = [1, 3] dans ℤ
sets::interval<double>::entire();                  // ℝ
I.contains(0.5); I.subset_of(J); I == J;           // appartenance, inclusion, égalité d'ensembles
intersection(I, J); convex_hull(I, J);
I + J; 2.0 * I + 1.0;                              // images : somme, affine
sets::increasing_image(I, f);                      // exp(ℝ) = ]0, +∞[
```

- **Bornes** : fermées par défaut ; `sets::open(a)` exclut a ; `wsl::infinity` (ou l'infini d'un
  flottant) dit qu'un côté n'est pas borné, et ce côté est ouvert (∞ n'est pas un réel). Dans un
  ensemble discret, l'ouverture se ferme sur le voisin : ]0, 3] = [1, 3] dans ℤ.
- **Vide** : a > b, ou ]a, a] : l'ensemble vide, comme {x : a ≤ x ≤ b}.
- **Images** : le plus petit intervalle qui contient l'image (bornes flottantes arrondies vers
  l'extérieur) ; une image monotone prend les limites aux côtés infinis, non atteintes.
- **Écriture explicite du type** : `sets::interval<double>(sets::open(0), 1)` ; sans le type, des
  bornes entières désigneraient une partie de ℤ.
