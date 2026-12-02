#pragma once

// Les nombres de la bibliothèque (design/interfaces.md, décisions 58 à 60, 62, 74 et 75) : le
// concept wsl::number, et pour chaque type l'ensemble qu'il représente et la garantie de ses
// opérations. La garantie est portée par le type (décision 58) ; le type d'un résultat vient de la
// clôture de l'ensemble par l'opération (rational / rational : rational ; integer / integer :
// rational, ℤ n'étant pas clos par la division).
//
//   static_assert(wsl::number<double> && wsl::number<wsl::rational> && !wsl::number<long double>);
//   wsl::number_set_v<wsl::rational> == wsl::number_set::rationals
//   wsl::guarantee_v<double> == wsl::guarantee::approximate
//
// La liste des types acceptés est fermée (décision 65) : float, double, les entiers machine
// (sauf bool et les types de caractères), et les types de la bibliothèque, déclarés ici sans être
// définis. long double est refusé : sa précision dépend de la plateforme (décision 62).
//
// Mélange : un flottant mêlé à un type exact ne compile pas (0.1 n'est pas 1/10, décision 60) ;
// un entier machine se mêle à tout ; une donnée en double entre par une conversion écrite,
// vérifiée (wsl::rational(d), décision 69).
//
// Constantes exactes et littéral _q : <wsl/number/constant>, inclus ici (décisions 70 et 75).
//
// Léger : les domaines n'incluent que cet en-tête (décision 74).

#include <wsl/modes.hpp>
#include <wsl/number/constant.hpp>
#include <wsl/number/detail/decimal.hpp>
#include <wsl/number/tribool.hpp>

#include <concepts>
#include <format>
#include <string>
#include <type_traits>

namespace wsl
{
    // Les types de la bibliothèque, déclarés d'avance : la liste fermée.
    class integer;
    class rational;
    class real;
    template <class F>
    class certified;

    enum class number_set
    {
        integers,     // ℤ
        rationals,    // ℚ
        reals,        // ℝ
        complexes     // ℂ
    };

    enum class guarantee
    {
        approximate,  // float, double : erreur bornée et documentée
        certified,    // certified<F> : un encadrement qui contient la vraie valeur
        exact         // entiers, rationnels, réels calculables : la vraie valeur
    };

    // L'infini, comme borne : wsl::infinity (+∞) et −wsl::infinity (−∞) disent qu'un côté n'est pas
    // borné (sets::interval<T>(0, wsl::infinity) = [0, +∞[, décision 76), pour tout T.
    struct negative_infinity_t
    {
        explicit constexpr negative_infinity_t() = default;
    };
    struct infinity_t
    {
        explicit constexpr infinity_t() = default;
        friend constexpr negative_infinity_t operator-(infinity_t) noexcept { return negative_infinity_t(); }
    };
    inline constexpr infinity_t infinity{};

    namespace detail::numbers
    {
        // Construction d'un certified par des bornes calculées (fonctions de la bibliothèque).
        struct from_bounds_t
        {
            explicit from_bounds_t() = default;
        };
        inline constexpr from_bounds_t from_bounds{};
    }

    namespace detail::numbers
    {
        template <class T>
        concept machine_integer = std::integral<T> && !std::same_as<T, bool> && !std::same_as<T, char>
                               && !std::same_as<T, wchar_t> && !std::same_as<T, char8_t>
                               && !std::same_as<T, char16_t> && !std::same_as<T, char32_t>;

        template <class T>
        struct traits
        {
            static constexpr bool known = false;
        };
        template <machine_integer T>
        struct traits<T>
        {
            static constexpr bool known = true;
            static constexpr number_set set = number_set::integers;
            static constexpr guarantee kind = guarantee::exact;   // sauf débordement, comme en C++
        };
        template <>
        struct traits<float>
        {
            static constexpr bool known = true;
            static constexpr number_set set = number_set::reals;
            static constexpr guarantee kind = guarantee::approximate;
        };
        template <>
        struct traits<double> : traits<float>
        {
        };
        template <>
        struct traits<integer>
        {
            static constexpr bool known = true;
            static constexpr number_set set = number_set::integers;
            static constexpr guarantee kind = guarantee::exact;
        };
        template <>
        struct traits<rational>
        {
            static constexpr bool known = true;
            static constexpr number_set set = number_set::rationals;
            static constexpr guarantee kind = guarantee::exact;
        };
        // Réel calculable : ℝ, exact (chaque opération l'est ; la lecture en double arrondit).
        template <>
        struct traits<real>
        {
            static constexpr bool known = true;
            static constexpr number_set set = number_set::reals;
            static constexpr guarantee kind = guarantee::exact;
        };
        // Encadrement certifié : ℝ, certifié (décision 76).
        template <class F>
            requires(std::same_as<F, float> || std::same_as<F, double>)
        struct traits<certified<F>>
        {
            static constexpr bool known = true;
            static constexpr number_set set = number_set::reals;
            static constexpr guarantee kind = guarantee::certified;
        };
    }

    // Un nombre de la bibliothèque (cv et références ignorés).
    template <class T>
    concept number = detail::numbers::traits<std::remove_cvref_t<T>>::known;

    template <number T>
    inline constexpr number_set number_set_v = detail::numbers::traits<std::remove_cvref_t<T>>::set;

    template <number T>
    inline constexpr guarantee guarantee_v = detail::numbers::traits<std::remove_cvref_t<T>>::kind;

    // Un nombre exact (entiers, rationnels…) et un flottant ne se mêlent pas (décision 60).
    template <class T>
    concept exact_number = number<T> && guarantee_v<T> == guarantee::exact;

    namespace detail::numbers
    {
        template <class>
        inline constexpr bool always_false = false;

        // Le message du refus d'un mélange, déclenché par une surcharge réservée à cela.
        template <class F>
        constexpr void refuse_floating_mix() noexcept
        {
            static_assert(always_false<F>,
                          "wsl : un flottant ne se mêle pas à un nombre exact (0.1 n'est pas 1/10) : écrire "
                          "0.1_q (using namespace wsl::literals), ou wsl::rational(x) pour la valeur exacte "
                          "du flottant x (design/interfaces.md, décision 60)");
        }
    }

    // Écriture décimale (décision 76) : wsl::to_string(x) et wsl::to_string(x, n) (n chiffres
    // significatifs) pour tous les nombres, les types de la machine compris : le même texte que
    // std::format("{}") et std::format("{:.n}").
    template <detail::numbers::machine_integer I>
    std::string to_string(I n)
    {
        return std::to_string(n);
    }
    template <detail::numbers::machine_integer I>
    std::string to_string(I n, int digits)
    {
        std::string const magnitude = std::to_string(n);
        bool const negative = n < 0;
        detail::numbers::decimal_text d{negative, negative ? magnitude.substr(1) : magnitude, 0};
        d.exponent = static_cast<int>(d.digits.size()) - 1;
        detail::numbers::decimal_spec const spec{'g', digits};
        int const P = detail::numbers::significant_digits(spec);
        return detail::numbers::render(detail::numbers::round_digits_at(d, d.exponent - P + 1), spec);
    }
    template <std::floating_point F>
        requires number<F>
    std::string to_string(F x)
    {
        return std::format("{}", x);
    }
    template <std::floating_point F>
        requires number<F>
    std::string to_string(F x, int digits)
    {
        return std::format("{:.{}}", x, digits);
    }
}
