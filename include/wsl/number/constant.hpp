#pragma once

// Les constantes exactes et le littéral _q (design/interfaces.md, décisions 60, 70 et 75) : une
// constante (un littéral décimal, π, e…) garde sa valeur exacte et s'évalue dans le type qu'elle
// rencontre — celui de l'autre opérande, ou de la variable qui la reçoit —, opération par
// opération. Une expression de constantes et d'entiers (2 * pi, 0.1_q / 3) reste une constante.
//
//   using namespace wsl::literals;
//   double a = 2 * x + 0.1_q;            // x double : le double le plus proche de 1/10
//   wsl::rational q = 0.1_q;             // 1/10 exactement
//   float f = 0.1_q;                     // l'arrondi correct de 1/10 dans float
//   template <wsl::number T> T g(T x) { return 2 * x + 0.1_q; }   // un code pour tous les types
//
// En double, une expression est évaluée opération par opération (2 * pi / 3 n'est pas l'arrondi
// correct de 2π/3). Une constante non entière refuse un type entier, une constante irrationnelle
// refuse rational, à la compilation. Les feuilles sont gardées par valeur : rien ne pend.

#include <wsl/modes.hpp>
#include <wsl/number/detail/magnitude.hpp>

#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <string_view>
#include <type_traits>

namespace wsl
{
    class integer;
    class rational;
    class real;
    template <class F>
    class certified;

    namespace detail::numbers
    {
        template <class T>
        inline constexpr bool is_certified = false;
        template <class F>
        inline constexpr bool is_certified<certified<F>> = true;
        template <class T>
        inline constexpr bool is_real = std::same_as<std::remove_cvref_t<T>, real>;

        // Identité des constantes nommées et des fonctions élémentaires, pour les types qui les
        // réalisent sans que leurs en-têtes se connaissent (real et constants, real et
        // elementary_functions : décision 74).
        enum class constant_id
        {
            e,
            log2e,
            log10e,
            pi,
            inv_pi,
            inv_sqrtpi,
            ln2,
            ln10,
            sqrt2,
            sqrt3,
            inv_sqrt3,
            egamma,
            phi
        };
        enum class elementary
        {
            exp,
            exp2,
            expm1,
            log,
            log2,
            log10,
            log1p,
            sin,
            cos,
            tan,
            atan,
            cbrt,
            sqrt,
            erf,                                        // fonctions spéciales (#125)
            erfc,
            erf_inv,
            lgamma,
            tgamma
        };

        // Les fonctions spéciales sur certified<F>, évaluées par wsl::real (<wsl/numbers/real>) :
        // static std::pair<F, F> apply(elementary, F lower, F upper).
        template <class F>
        struct certified_evaluator;

        // Marque des constantes (feuilles et expressions).
        struct constant_base
        {
        };
        template <class C>
        concept constant = std::derived_from<std::remove_cvref_t<C>, constant_base>;

        // Rend un nom dépendant de T (pour nommer integer et rational, incomplets ici).
        template <class T, class U>
        using dependent = std::conditional_t<sizeof(T*) != 0, U, void>;

        template <class>
        inline constexpr bool always_false_constant = false;

        template <class T>
        concept machine_integer_type = std::integral<T> && !std::same_as<T, bool> && !std::same_as<T, char>
                                    && !std::same_as<T, wchar_t> && !std::same_as<T, char8_t>
                                    && !std::same_as<T, char16_t> && !std::same_as<T, char32_t>;

        // Les types vers lesquels une constante se convertit implicitement (elle y est évaluée).
        template <class T>
        concept conversion_target = std::floating_point<T> || machine_integer_type<T> || std::same_as<T, integer>
                                 || std::same_as<T, rational> || std::same_as<T, real> || is_certified<T>;

        template <class T, class C>
        constexpr T evaluate(C const& c);

        // Conversion implicite d'une constante vers le type qui la reçoit : double d = 0.1_q.
#define WSL_CONSTANT_CONVERSION                                                                                        \
        template <class T>                                                                                             \
            requires conversion_target<T> && (!std::same_as<T, long double>)                                           \
        constexpr operator T() const                                                                                   \
        {                                                                                                              \
            return evaluate<T>(*this);                                                                                 \
        }

        // --- Littéral décimal : m · 10^k ---------------------------------------------------------

        // Les chiffres significatifs (sans point ni séparateur) et l'exposant décimal d'un littéral.
        template <std::size_t N>
        struct decimal_digits
        {
            std::array<char, N> digits{};
            std::size_t length = 0;
            int exponent = 0;        // valeur = digits · 10^exponent
            bool valid = true;
        };

        template <char... C>
        consteval auto parse_decimal()
        {
            constexpr std::size_t N = sizeof...(C);
            constexpr std::array<char, N> text{C...};
            decimal_digits<N> d;
            std::size_t i = 0;
            bool point = false;
            int fraction = 0;
            if (N > 1 && text[0] == '0' && (text[1] == 'x' || text[1] == 'X' || text[1] == 'b' || text[1] == 'B'))
                d.valid = false;     // hexadécimal, binaire : refusés
            for (; i < N && d.valid; ++i)
            {
                char const c = text[i];
                if (c >= '0' && c <= '9')
                {
                    if (d.length != 0 || c != '0')
                        d.digits[d.length++] = c;
                    if (point)
                        ++fraction;
                }
                else if (c == '.' && !point)
                    point = true;
                else if (c == '\'')
                    continue;
                else if (c == 'e' || c == 'E')
                    break;
                else
                    d.valid = false;
            }
            int exponent = 0;
            if (i < N && d.valid)
            {
                ++i;                 // le « e »
                bool negative = false;
                if (i < N && (text[i] == '+' || text[i] == '-'))
                    negative = text[i++] == '-';
                if (i == N)
                    d.valid = false;
                for (; i < N && d.valid; ++i)
                {
                    if (text[i] == '\'')
                        continue;
                    if (text[i] < '0' || text[i] > '9' || exponent > 100000)
                        d.valid = false;
                    else
                        exponent = 10 * exponent + (text[i] - '0');
                }
                if (negative)
                    exponent = -exponent;
            }
            d.exponent = exponent - fraction;
            // Zéros de queue : dans l'exposant.
            while (d.length > 0 && d.digits[d.length - 1] == '0')
            {
                --d.length;
                ++d.exponent;
            }
            if (d.length == 0)
                d.exponent = 0;
            return d;
        }

        consteval integers::big big_of(std::string_view digits)
        {
            integers::big m;
            for (char c : digits)
                m = m * integers::big(10) + integers::big(static_cast<std::uint64_t>(c - '0'));
            return m;
        }

        consteval integers::big power_of_ten(int k)
        {
            integers::big r(1);
            for (int i = 0; i < k; ++i)
                r = r * integers::big(10);
            return r;
        }

        // L'arrondi correct de m · 10^k dans F (au plus proche, pair).
        template <class F>
        consteval F decimal_to_floating(std::string_view digits, int k)
        {
            if (digits.empty())
                return F(0);
            integers::big const m = big_of(digits);
            if (k >= 0)
                return integers::round_scaled<F>(false, m * power_of_ten(k), 0);
            integers::big const d = power_of_ten(-k);
            int const s = std::numeric_limits<F>::digits + 4 + d.bit_length() - m.bit_length();
            auto const [q, r] = integers::divide(s > 0 ? m.shifted_left(s) : m, d);
            return integers::round_scaled<F>(false, q, s > 0 ? -s : 0, !r.is_zero());
        }

        template <char... C>
        struct decimal : constant_base
        {
            static constexpr auto parsed = parse_decimal<C...>();
            static_assert(parsed.valid, "wsl : _q attend un littéral décimal (chiffres, point, exposant e)");
            static constexpr std::string_view digits{parsed.digits.data(), parsed.length};
            static constexpr int exponent = parsed.exponent;
            static constexpr bool integral = exponent >= 0;
            static constexpr double as_double = decimal_to_floating<double>(digits, exponent);
            static constexpr float as_float = decimal_to_floating<float>(digits, exponent);
            WSL_CONSTANT_CONVERSION
        };

        // --- Constantes nommées (π, e…) : leurs arrondis corrects, et l'extension par les types --

        template <class Tag>
        struct named : constant_base
        {
            using tag = Tag;
            WSL_CONSTANT_CONVERSION
        };

        // La valeur d'une constante nommée dans un type exact ou rigoureux : spécialisée par les
        // types qui savent la représenter (real, certified) ; rational la refuse.
        template <class Tag, class T>
        struct named_value
        {
            static_assert(always_false_constant<T>, "wsl : cette constante est irrationnelle : elle n'a pas de valeur "
                                                    "exacte dans ce type (design/interfaces.md, décision 70)");
        };

        // --- Expressions ---------------------------------------------------------------------------

        // Un entier machine dans une expression de constantes.
        struct whole : constant_base
        {
            std::int64_t value;
            WSL_CONSTANT_CONVERSION
        };

        template <class Op, class A, class B>
        struct binary : constant_base
        {
            A left;
            B right;
            WSL_CONSTANT_CONVERSION
        };
        template <class A>
        struct negated : constant_base
        {
            A operand;
            WSL_CONSTANT_CONVERSION
        };

        struct plus_op
        {
            template <class T>
            static constexpr T apply(T const& a, T const& b) { return a + b; }
        };
        struct minus_op
        {
            template <class T>
            static constexpr T apply(T const& a, T const& b) { return a - b; }
        };
        struct times_op
        {
            template <class T>
            static constexpr T apply(T const& a, T const& b) { return a * b; }
        };
        struct divided_op
        {
            template <class T>
            static constexpr T apply(T const& a, T const& b) { return a / b; }
        };

        // La valeur d'une constante dans le type T, opération par opération.
        template <class T, class C>
        constexpr T evaluate(C const& c)
        {
            if constexpr (std::same_as<C, whole>)
                return static_cast<T>(c.value);
            else if constexpr (requires { C::digits; C::exponent; })
            {
                if constexpr (std::same_as<T, double>)
                    return C::as_double;
                else if constexpr (std::same_as<T, float>)
                    return C::as_float;
                else
                {
                    static_assert(C::integral || !std::is_integral_v<T>,
                                  "wsl : ce littéral n'est pas entier : il n'a pas de valeur dans un type entier "
                                  "(écrire wsl::rational(n) + …)");
                    if constexpr (std::is_integral_v<T>)
                    {
                        T v = 0;
                        for (char d : C::digits)
                            v = static_cast<T>(10 * v + (d - '0'));
                        for (int i = 0; i < C::exponent; ++i)
                            v = static_cast<T>(10 * v);
                        return v;
                    }
                    else
                    {
                        using Int = dependent<T, integer>;
                        using Rat = dependent<T, rational>;
                        Int const m(C::digits.empty() ? std::string_view("0") : C::digits);
                        Int const scale = Int(10).pow(static_cast<unsigned>(C::exponent < 0 ? -C::exponent : C::exponent));
                        if constexpr (std::same_as<T, Int>)
                        {
                            static_assert(C::integral, "wsl : ce littéral n'est pas entier");
                            return m * scale;
                        }
                        else
                            return T(C::exponent >= 0 ? Rat(m * scale) : Rat(m, scale));
                    }
                }
            }
            else if constexpr (requires { typename C::tag; })
            {
                using Tag = typename C::tag;
                if constexpr (std::same_as<T, double>)
                    return Tag::as_double;
                else if constexpr (std::same_as<T, float>)
                    return Tag::as_float;
                else
                    return named_value<Tag, T>::value();
            }
            else if constexpr (requires { c.operand; })
                return -evaluate<T>(c.operand);
            else
                return [&]<class Op, class A, class B>(binary<Op, A, B> const& e) {
                    return Op::template apply<T>(evaluate<T>(e.left), evaluate<T>(e.right));
                }(c);
        }

        // Un opérande d'expression : une constante, ou un entier machine (feuille « whole »).
        template <class X>
        constexpr auto as_constant(X const& x)
        {
            if constexpr (constant<X>)
                return x;
            else
                return whole{{}, static_cast<std::int64_t>(x)};
        }

        template <class X>
        concept constant_operand = constant<X> || machine_integer_type<std::remove_cvref_t<X>>;

        // Le type rencontré par une constante : un nombre qui n'est ni une constante ni un entier
        // machine (un entier machine prolonge l'expression).
        template <class T>
        concept meeting_type = !constant<T> && !machine_integer_type<std::remove_cvref_t<T>>
                            && (std::floating_point<std::remove_cvref_t<T>> || std::is_class_v<std::remove_cvref_t<T>>);
    }

    // Littéral exact : 0.1_q vaut 1/10 (décision 75). using namespace wsl::literals;
    inline namespace literals
    {
        template <char... C>
        consteval detail::numbers::decimal<C...> operator""_q()
        {
            return {};
        }
    }

    namespace detail::numbers
    {
        // Constante et constante (ou entier machine) : une expression.
#define WSL_CONSTANT_OPERATOR(op, name)                                                                                \
        template <class A, class B>                                                                                    \
            requires constant_operand<A> && constant_operand<B> && (constant<A> || constant<B>)                        \
        constexpr auto operator op(A const& a, B const& b)                                                             \
        {                                                                                                              \
            auto const l = as_constant(a);                                                                             \
            auto const r = as_constant(b);                                                                             \
            return binary<name, decltype(l), decltype(r)>{{}, l, r};                                                   \
        }                                                                                                              \
        template <constant C, meeting_type T>                                                                          \
            requires requires(T const& x) { x op x; }                                                                  \
        constexpr auto operator op(C const& c, T const& x)                                                             \
        {                                                                                                              \
            return evaluate<std::remove_cvref_t<T>>(c) op x;                                                           \
        }                                                                                                              \
        template <constant C, meeting_type T>                                                                          \
            requires requires(T const& x) { x op x; }                                                                  \
        constexpr auto operator op(T const& x, C const& c)                                                             \
        {                                                                                                              \
            return x op evaluate<std::remove_cvref_t<T>>(c);                                                           \
        }
        WSL_CONSTANT_OPERATOR(+, plus_op)
        WSL_CONSTANT_OPERATOR(-, minus_op)
        WSL_CONSTANT_OPERATOR(*, times_op)
        WSL_CONSTANT_OPERATOR(/, divided_op)
#undef WSL_CONSTANT_OPERATOR

        template <constant C>
        constexpr auto operator-(C const& c)
        {
            return negated<C>{{}, c};
        }

        // Comparaisons avec un nombre : dans son type.
        template <constant C, meeting_type T>
            requires requires(T const& x) { x == x; }
        constexpr bool operator==(C const& c, T const& x)
        {
            return evaluate<std::remove_cvref_t<T>>(c) == x;
        }
        template <constant C, meeting_type T>
            requires requires(T const& x) { x <=> x; }
        constexpr auto operator<=>(C const& c, T const& x)
        {
            return evaluate<std::remove_cvref_t<T>>(c) <=> x;
        }
    }
}

#undef WSL_CONSTANT_CONVERSION

// Affichage d'une constante : sa valeur en double.
template <wsl::detail::numbers::constant C>
struct std::formatter<C> : std::formatter<double>
{
    auto format(C const& c, std::format_context& context) const
    {
        return std::formatter<double>::format(wsl::detail::numbers::evaluate<double>(c), context);
    }
};
