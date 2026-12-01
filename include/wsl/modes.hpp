#pragma once

// Modes de calcul, les mêmes dans toutes les bibliothèques (design/interfaces.md, décisions 51,
// 58 et 63). La garantie d'une composition est portée par le type des nombres (décision 58) ;
// sur un type approché (float, double), une seule étiquette, wsl::exact, exige l'arrondi
// correct d'une opération prise isolément, défini par équivalence :
//
//   f(x, wsl::exact)  ≡  static_cast<double>(f(wsl::real(x)))
//
// calculé sans graphe (Ziv, superaccumulateur, rationnels exacts). Sans étiquette : l'algorithme
// approché, d'erreur bornée et documentée. Une fonction qui ne peut pas honorer wsl::exact le
// refuse à la compilation (contrainte requires, donc détectable : requires { f(x, wsl::exact); }).
// Pour un tirage, l'équivalence est une égalité en loi (décision 72).
//
//   double y = ef::exp(x, wsl::exact);
//
// Reproductibilité (décision 51, sans étiquette) : à build égal, mêmes bits ; d'une plateforme
// à l'autre, même résultat à la borne d'erreur près ; mêmes bits partout avec wsl::exact.

#include <concepts>
#include <type_traits>

namespace wsl
{
    struct exact_t
    {
    };
    inline constexpr exact_t exact{};

    template <class T>
    concept mode = std::same_as<T, exact_t>;

    // Un jeu d'étiquettes valide : au plus une.
    template <class... M>
    concept mode_set = (mode<M> && ...) && sizeof...(M) <= 1;

    namespace detail
    {
        // L'algorithme sans étiquette (approché), pour l'aiguillage interne : la variante
        // approchée d'un tirage (law.sample(g, approximate_t{})). Pas une étiquette publique.
        struct approximate_t
        {
        };
    }

    // Algorithme résultant des étiquettes passées à une fonction.
    template <mode... M>
        requires(sizeof...(M) <= 1)
    using algorithm_of = std::conditional_t<sizeof...(M) == 1, exact_t, detail::approximate_t>;

    // Étiquettes acceptées par une opération sans version exacte (décision 57) : aucune.
    // Le refus est une contrainte, donc détectable : requires { sf::erf(x, wsl::exact); } est faux.
    template <class... M>
    concept approximate_allowed = mode_set<M...> && sizeof...(M) == 0;

    // Vrai si exact est demandé parmi les étiquettes M.
    template <mode... M>
    inline constexpr bool exact_requested = (std::same_as<M, exact_t> || ...);
}
