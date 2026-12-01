// Modes de calcul (design/interfaces.md, décisions 51 et 63) : une seule étiquette, wsl::exact.
#include <wsl/modes.hpp>

#include <cstdio>
#include <type_traits>

int main()
{
    static_assert(wsl::mode<wsl::exact_t> && !wsl::mode<int> && !wsl::mode<wsl::detail::approximate_t>);

    // Jeux d'étiquettes : au plus une.
    static_assert(wsl::mode_set<> && wsl::mode_set<wsl::exact_t> && !wsl::mode_set<wsl::exact_t, wsl::exact_t>);
    static_assert(!wsl::mode_set<int>);

    // Sans étiquette : l'algorithme approché ; wsl::exact : l'arrondi correct.
    static_assert(std::is_same_v<wsl::algorithm_of<>, wsl::detail::approximate_t>);
    static_assert(std::is_same_v<wsl::algorithm_of<wsl::exact_t>, wsl::exact_t>);
    static_assert(wsl::approximate_allowed<> && !wsl::approximate_allowed<wsl::exact_t>);
    static_assert(wsl::exact_requested<wsl::exact_t> && !wsl::exact_requested<>);

    std::puts("modes : OK");
}
