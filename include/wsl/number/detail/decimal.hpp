#pragma once

// Écriture décimale des nombres (design/interfaces.md, décision 76) : la syntaxe de std::format
// pour un double ({}, {:.50}, {:.50f}, {:.20e}, {:.5g}), chaque chiffre affiché étant l'arrondi
// correct (au pair) du nombre ; un nombre encadré dont le dernier chiffre demandé n'est pas décidé
// s'écrit avec ses seuls chiffres garantis, suivis de « … ».
//
// Une écriture : signe, chiffres d₁d₂…dₙ, exposant X (la valeur ±d₁,d₂…dₙ · 10^X).

#include <cstddef>
#include <format>
#include <string>
#include <string_view>
#include <type_traits>

namespace wsl::detail::numbers
{
    // Une spécification de format : type ('g' par défaut, 'e', 'f') et précision (−1 : absente).
    struct decimal_spec
    {
        char type = 'g';
        int precision = -1;
        int precision_argument = -1;    // {:.{}} : l'indice de l'argument qui donne la précision
    };

    // Lit « [.précision][type] » ; toute autre spécification est refusée (à la compilation pour
    // std::format). required : la précision est exigée (wsl::real).
    template <class Context>
    constexpr typename Context::iterator parse_decimal_spec(Context& context, decimal_spec& spec, bool required,
                                                           char const* message)
    {
        auto it = context.begin();
        auto const end = context.end();
        if (it != end && *it == '.' && it + 1 != end && *(it + 1) == '{')
        {
            it += 2;
            if (it != end && *it == '}')
            {
                spec.precision_argument = static_cast<int>(context.next_arg_id());
                ++it;
            }
            else
            {
                int id = 0;
                while (it != end && *it >= '0' && *it <= '9')
                    id = 10 * id + (*it++ - '0');
                if (it == end || *it != '}')
                    throw std::format_error("wsl : précision dynamique mal écrite");
                context.check_arg_id(static_cast<std::size_t>(id));
                spec.precision_argument = id;
                ++it;
            }
            spec.precision = 0;
        }
        else if (it != end && *it == '.')
        {
            ++it;
            if (it == end || *it < '0' || *it > '9')
                throw std::format_error("wsl : précision attendue après « . »");
            int p = 0;
            while (it != end && *it >= '0' && *it <= '9')
            {
                p = 10 * p + (*it - '0');
                if (p > 100000)
                    throw std::format_error("wsl : précision trop grande");
                ++it;
            }
            spec.precision = p;
        }
        if (it != end && (*it == 'e' || *it == 'f' || *it == 'g'))
            spec.type = *it++;
        if (it != end && *it != '}')
            throw std::format_error("wsl : seules la précision et le type (e, f, g) sont acceptés");
        if (required && spec.precision < 0)
            throw std::format_error(message);
        return it;
    }

    // La précision dynamique lue dans les arguments du format.
    template <class Context>
    decimal_spec resolved(decimal_spec spec, Context& context)
    {
        if (spec.precision_argument >= 0)
        {
            spec.precision = std::visit_format_arg(
                [](auto const& v) -> int {
                    if constexpr (std::is_integral_v<std::remove_cvref_t<decltype(v)>> && !std::is_same_v<std::remove_cvref_t<decltype(v)>, bool>)
                    {
                        if (v < 0)
                            throw std::format_error("wsl : précision négative");
                        return static_cast<int>(v);
                    }
                    else
                        throw std::format_error("wsl : la précision doit être un entier");
                },
                context.arg(static_cast<std::size_t>(spec.precision_argument)));
            spec.precision_argument = -1;
        }
        return spec;
    }

    struct decimal_text
    {
        bool negative = false;
        std::string digits = "0";   // sans zéro de tête (sauf la valeur 0)
        int exponent = 0;

        friend constexpr bool operator==(decimal_text const&, decimal_text const&) = default;
    };

    // Le nombre de chiffres significatifs qu'une spécification demande (general et e) ; pour f,
    // la précision est un nombre de décimales.
    // (précision absente : 6, comme printf).
    constexpr int significant_digits(decimal_spec const& spec)
    {
        int const p = spec.precision < 0 ? 6 : spec.precision;
        if (spec.type == 'e')
            return p + 1;
        return p == 0 ? 1 : p;
    }

    // Arrondi au pair d'une écriture exacte (chiffres d'un entier, exposant) à la position 10^k :
    // pour les entiers machine, sans arithmétique multiprécision.
    constexpr decimal_text round_digits_at(decimal_text d, int k)
    {
        int const keep = d.exponent - k + 1;                    // chiffres gardés
        int const n = static_cast<int>(d.digits.size());
        if (keep >= n)
            return d;
        if (keep < 0)
            return {};
        std::string head = d.digits.substr(0, static_cast<std::size_t>(keep));
        char const first = d.digits[static_cast<std::size_t>(keep)];
        bool rest = false;
        for (int i = keep + 1; i < n; ++i)
            rest = rest || d.digits[static_cast<std::size_t>(i)] != '0';
        bool const last_odd = !head.empty() && (head.back() - '0') % 2 == 1;
        bool const up = first > '5' || (first == '5' && (rest || last_odd));
        int exponent = d.exponent;
        if (up)
        {
            int i = keep - 1;
            while (i >= 0 && head[static_cast<std::size_t>(i)] == '9')
                head[static_cast<std::size_t>(i--)] = '0';
            if (i >= 0)
                ++head[static_cast<std::size_t>(i)];
            else
            {
                head.insert(head.begin(), '1');
                ++exponent;
            }
        }
        if (head.empty())
            return {};
        // Zéros de queue : gardés pour la position, retirés de l'écriture.
        while (head.size() > 1 && head.back() == '0')
            head.pop_back();
        if (head == "0")
            return {};
        return {d.negative, head, exponent};
    }

    // L'écriture d'une valeur arrondie, comme std::format l'écrirait pour un double.
    inline std::string render(decimal_text const& d, decimal_spec const& spec)
    {
        auto fixed = [&](int decimals) {
            std::string s;
            std::string_view const digits = d.digits;
            int const X = d.digits == "0" ? 0 : d.exponent;
            auto digit_at = [&](int position) -> char {      // chiffre de 10^position
                int const index = X - position;
                return index >= 0 && index < static_cast<int>(digits.size()) ? digits[static_cast<std::size_t>(index)] : '0';
            };
            for (int position = X < 0 ? 0 : X; position >= 0; --position)
                s.push_back(digit_at(position));
            if (decimals > 0)
            {
                s.push_back('.');
                for (int position = -1; position >= -decimals; --position)
                    s.push_back(digit_at(position));
            }
            return s;
        };
        auto scientific = [&](int decimals) {
            std::string s(1, d.digits[0]);
            if (decimals > 0)
            {
                s.push_back('.');
                for (int i = 1; i <= decimals; ++i)
                    s.push_back(i < static_cast<int>(d.digits.size()) ? d.digits[static_cast<std::size_t>(i)] : '0');
            }
            int const X = d.digits == "0" ? 0 : d.exponent;
            return s + std::format("e{}{:02}", X < 0 ? '-' : '+', X < 0 ? -X : X);
        };
        auto trim = [](std::string s) {
            auto const e = s.find('e');
            std::string tail = e == std::string::npos ? "" : s.substr(e);
            std::string body = e == std::string::npos ? s : s.substr(0, e);
            if (body.find('.') != std::string::npos)
            {
                while (body.back() == '0')
                    body.pop_back();
                if (body.back() == '.')
                    body.pop_back();
            }
            return body + tail;
        };
        std::string body;
        if (spec.type == 'f')
            body = fixed(spec.precision < 0 ? 6 : spec.precision);
        else if (spec.type == 'e')
            body = scientific(spec.precision < 0 ? 6 : spec.precision);
        else
        {
            int const P = significant_digits(spec);
            int const X = d.digits == "0" ? 0 : d.exponent;
            body = trim(P > X && X >= -4 ? fixed(P - 1 - X) : scientific(P - 1));
        }
        return d.negative ? "-" + body : body;
    }
}
