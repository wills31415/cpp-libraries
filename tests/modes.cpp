// Modes de calcul (design/interfaces.md, décisions 24 à 27, 51) : étiquettes, défaut.
#include <wsl/modes.hpp>

#include <cstdio>
#include <type_traits>

namespace
{
    struct some_function
    {
    };
}

// Une bibliothèque déclare une vraie variante par spécialisation.
template <>
inline constexpr bool wsl::provides<some_function, wsl::approximate_t> = true;

int main()
{
    // L'axe de l'algorithme, son concept, exigence et permission.
    static_assert(wsl::algorithm_mode<wsl::approximate_t> && wsl::algorithm_mode<wsl::exact_t>);
    static_assert(!wsl::mode<int>);
    static_assert(wsl::is_requirement<wsl::exact_t> && !wsl::is_requirement<wsl::approximate_t>);

    // Jeux d'étiquettes : au plus une.
    static_assert(wsl::mode_set<> && wsl::mode_set<wsl::exact_t> && !wsl::mode_set<wsl::exact_t, wsl::approximate_t>);
    static_assert(!wsl::mode_set<int>);
    static_assert(std::is_same_v<wsl::algorithm_of<wsl::exact_t>, wsl::exact_t>);

    // Défaut : la permission, sauf option globale (WSL_EXACT).
#if WSL_EXACT
    static_assert(std::is_same_v<wsl::default_algorithm, wsl::exact_t>);
#else
    static_assert(std::is_same_v<wsl::default_algorithm, wsl::approximate_t>);
    static_assert(std::is_same_v<wsl::algorithm_of<>, wsl::approximate_t>);
    // L'espace de noms en ligne porte le défaut.
    static_assert(std::is_same_v<wsl::defaults_approximate::exact_t, wsl::exact_t>);
#endif

    // wsl::provides : faux sauf déclaration.
    static_assert(wsl::provides<some_function, wsl::approximate_t>);
    static_assert(!wsl::provides<some_function, wsl::exact_t>);

    std::puts("modes : OK");
}
