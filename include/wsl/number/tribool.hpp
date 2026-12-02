#pragma once

// wsl::tribool : le résultat d'une comparaison qui peut ne pas être tranchée (design/
// interfaces.md, décisions 64 et 75) : vrai, faux, ou wsl::undecided. Sur deux intervalles,
// [1, 3] < [2, 4] n'est ni vrai ni faux ; sur deux réels calculables égaux, x < y ne se tranche
// jamais. Connecteurs de la logique forte de Kleene : faux ∧ indécis = faux, vrai ∨ indécis =
// vrai, ¬indécis = indécis (surchargés : les deux opérandes sont toujours évalués).
//
//   wsl::tribool t = (I < J);
//   if (t.is_true()) { … } else if (t.is_false()) { … } else { … }   // indécis
//   if (I < J) { … }          // conversion en bool : wsl::undecidable si indécis
//
// La conversion en bool lève wsl::undecidable plutôt que de choisir une branche au hasard.

#include <stdexcept>

namespace wsl
{
    // Comparaison indécise convertie en bool.
    class undecidable : public std::domain_error
    {
    public:
        undecidable() : std::domain_error("wsl : comparaison indécise convertie en bool (tribool indécis)") {}
    };

    struct undecided_t
    {
        explicit constexpr undecided_t(int) noexcept {}
    };
    inline constexpr undecided_t undecided{0};

    class tribool
    {
    public:
        constexpr tribool(bool b) noexcept : value_(b ? state::yes : state::no) {}
        constexpr tribool(undecided_t) noexcept : value_(state::undecided) {}

        constexpr bool is_true() const noexcept { return value_ == state::yes; }
        constexpr bool is_false() const noexcept { return value_ == state::no; }
        constexpr bool is_undecided() const noexcept { return value_ == state::undecided; }

        // Vrai ou faux ; wsl::undecidable si indécis.
        constexpr explicit operator bool() const
        {
            if (value_ == state::undecided)
                throw undecidable();
            return value_ == state::yes;
        }

        friend constexpr tribool operator!(tribool a) noexcept
        {
            return a.is_undecided() ? tribool(undecided) : tribool(a.is_false());
        }
        friend constexpr tribool operator&&(tribool a, tribool b) noexcept
        {
            if (a.is_false() || b.is_false())
                return false;
            if (a.is_true() && b.is_true())
                return true;
            return undecided;
        }
        friend constexpr tribool operator||(tribool a, tribool b) noexcept
        {
            if (a.is_true() || b.is_true())
                return true;
            if (a.is_false() && b.is_false())
                return false;
            return undecided;
        }

        // Identité des valeurs (pas une comparaison logique) : t == wsl::undecided.
        friend constexpr bool operator==(tribool a, tribool b) noexcept { return a.value_ == b.value_; }
        friend constexpr bool operator==(tribool a, undecided_t) noexcept { return a.is_undecided(); }

    private:
        enum class state : unsigned char
        {
            no,
            yes,
            undecided
        };
        state value_;
    };
}
