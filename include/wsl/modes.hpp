#pragma once

// Modes de calcul, les mêmes dans toutes les bibliothèques (design/interfaces.md, décisions
// 24 à 27, 50, 51). Un seul axe, l'algorithme, deux noms ; le défaut est la permission,
// l'étiquette sert à exiger davantage :
//
//   approximate (défaut : erreur bornée et documentée)
//   exact       (le résultat de l'algorithme idéal : arrondi correct, tirage exact)
//
//   double y = ef::exp(x, wsl::exact);
//   auto z = law(g, wsl::approximate);
//
// exact est une exigence : une fonction qui ne peut pas l'honorer le refuse à la compilation.
// approximate est une permission, toujours acceptée : la fonction rend ce qu'elle a de mieux.
// wsl::provides<F, Mode> dit si F a une vraie variante pour une permission.
//
// Reproductibilité (décision 51, sans étiquette) : à build égal, mêmes bits ; d'une plateforme
// à l'autre, même résultat à la borne d'erreur près ; mêmes bits partout en exact.
//
// Défaut du projet : WSL_EXACT (option CMake du même nom, propagée à tout consommateur ; mode
// strict des décisions 41 et 50). Le défaut vit dans un espace de noms en ligne qui en porte le
// nom : deux parties d'un programme compilées avec des défauts différents ont des entités
// distinctes, et un mélange devient une erreur à l'édition de liens au lieu d'une violation
// silencieuse de la règle de la définition unique.

#include <concepts>
#include <type_traits>

#if !defined(WSL_EXACT)
#    define WSL_EXACT 0
#endif

// Espace de noms en ligne des entités qui dépendent du défaut : namespace wsl::inline
// WSL_DEFAULTS { … }.
#if WSL_EXACT
#    define WSL_DEFAULTS defaults_exact
#else
#    define WSL_DEFAULTS defaults_approximate
#endif

namespace wsl::inline WSL_DEFAULTS
{
    struct approximate_t
    {
    };
    struct exact_t
    {
    };

    inline constexpr approximate_t approximate{};
    inline constexpr exact_t exact{};

    template <class T>
    concept algorithm_mode = std::same_as<T, approximate_t> || std::same_as<T, exact_t>;
    template <class T>
    concept mode = algorithm_mode<T>;

    // Exigence ou permission (décision 25).
    template <mode M>
    inline constexpr bool is_requirement = std::same_as<M, exact_t>;

    // Défaut du projet (décision 27).
    using default_algorithm = std::conditional_t<WSL_EXACT != 0, exact_t, approximate_t>;

    // Un jeu d'étiquettes valide : au plus une.
    template <class... M>
    concept mode_set = (mode<M> && ...) && sizeof...(M) <= 1;

    // Mode résultant des étiquettes passées à une fonction : la sienne, ou le défaut du projet.
    namespace detail::modes
    {
        template <class... M>
        struct select
        {
            using type = default_algorithm;
        };
        template <class M>
        struct select<M>
        {
            using type = M;
        };
    }
    template <mode... M>
        requires(sizeof...(M) <= 1)
    using algorithm_of = typename detail::modes::select<M...>::type;

    // Étiquettes acceptées par une opération sans version exacte (décision 57) : wsl::approximate,
    // ou aucune hors de WSL_EXACT. Le refus est une contrainte, donc détectable :
    // requires { sf::erf(x, wsl::exact); } est faux.
    template <class... M>
    concept approximate_allowed = mode_set<M...> && !std::same_as<algorithm_of<M...>, exact_t>;

    // Vrai si exact est demandé explicitement parmi les étiquettes M (une fonction qui ne
    // sait pas être exacte refuse alors l'appel, décision 25).
    template <mode... M>
    inline constexpr bool exact_requested = (std::same_as<M, exact_t> || ...);

    // wsl::provides<F, M> : F a une vraie variante pour le mode M (une permission sans
    // variante propre est acceptée, mais rend le résultat le plus fort). Chaque
    // bibliothèque spécialise ce trait pour ses fonctions.
    template <class F, mode M>
    inline constexpr bool provides = false;
}
