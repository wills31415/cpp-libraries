#pragma once

// Outils internes des constructions de measure_theory (décisions 53 et 56) : domaine d'une mesure
// et extension héritée par les constructions, produits et sommes de valeurs des composantes
// arrondis une fois.

#include <wsl/measure_theory/measure.hpp>
#include <wsl/modes.hpp>
#include <wsl/random/detail/arithmetic.hpp>

#include <concepts>
#include <cstddef>
#include <type_traits>
#include <utility>

namespace wsl::inline WSL_DEFAULTS::measure_theory::detail
{
    namespace rd = wsl::random::detail;

    // Domaine d'une mesure (décision 56) : la théorie dont elle relève au-delà de la théorie de la
    // mesure (les lois : wsl::probability), déclaré par une fonction amie cachée
    // measure_domain(μ), trouvée par ADL. Une construction qui garde le domaine commun de ses
    // composantes (produit, puissance tensorielle, image, convolution : une probabilité reste une
    // probabilité ; pas la somme pondérée) hérite de l'extension de ce domaine, D::extension<Self>,
    // qui lui donne les membres de cette théorie (pour proba : J(g), J.cdf(x), J.mean()…) ;
    // measure_theory ne nomme aucun domaine.
    namespace domains
    {
        void measure_domain() = delete;                                     // pilule empoisonnée : ADL seule

        template <class M>
        struct of
        {
            using type = void;
        };
        template <class M>
            requires requires(M const& m) { measure_domain(m); }
        struct of<M>
        {
            using type = decltype(measure_domain(std::declval<M const&>()));
        };
    }
    template <class M>
    using domain_t = typename domains::of<M>::type;

    template <class... M>
    struct common_domain
    {
        using type = void;
    };
    template <class M0, class... M>
        requires(!std::is_void_v<domain_t<M0>> && (std::same_as<domain_t<M0>, domain_t<M>> && ...))
    struct common_domain<M0, M...>
    {
        using type = domain_t<M0>;
    };

    struct no_extension
    {
        friend constexpr bool operator==(no_extension, no_extension) noexcept = default;
    };
    template <class D, class Self>
    struct extension_of
    {
        using type = no_extension;
    };
    template <class D, class Self>
        requires(!std::is_void_v<D>)
    struct extension_of<D, Self>
    {
        using type = typename D::template extension<Self>;
    };
    // Base d'une construction Self de composantes M... qui garde leur domaine commun.
    template <class Self, class... M>
    using domain_extension = typename extension_of<typename common_domain<M...>::type, Self>::type;

    // Π vᵢ de valeurs positives, à l'échelle, arrondi une fois (0 si un facteur est nul ; un
    // facteur infini ou NaN est rendu tel quel).
    struct scaled_product
    {
        rd::scaled p = rd::normalized(1.0, 0.0);
        bool zero = false, special = false;
        double special_value = 0;

        constexpr void add(double v) noexcept
        {
            if (v == 0)
                zero = true;
            else if (!(v > 0) || !rd::is_finite(v))
            {
                special = true;
                special_value = v;
            }
            else
                p = p * rd::normalized(v, 0.0);
        }
        constexpr double result() const noexcept { return special ? special_value : zero ? 0.0 : rd::rounded(p); }
    };

    // Σ vᵢ en double-double, arrondi une fois (infinis et NaN propagés).
    struct compensated_sum
    {
        rd::sd::double_double s{0.0, 0.0};
        bool infinite = false;
        double special = 0;

        constexpr void add(double v) noexcept
        {
            if (!rd::is_finite(v))
            {
                infinite = true;
                special = special == 0 || v != v ? v : special + v;
            }
            else
                s = rd::sum(s, {v, 0.0});
        }
        constexpr double result() const noexcept { return infinite ? special : s.hi + s.lo; }
    };

        // a x + b, arrondi une fois (x, a quelconques ; infinis et NaN propagés).
        constexpr double linear(double a, double x, double b) noexcept
        {
            if (b == 0)
                return rd::sd::unfused_mul(a, x);
            if (a == 0 || x == 0)
                return b;
            if (!rd::is_finite(a) || !rd::is_finite(x))
                return rd::sd::unfused_mul(a, x) + b;
            bool const negative = (a < 0) != (x < 0);
            return rd::affine_scaled(b, negative, rd::normalized(rd::magnitude(a), 0.0) * rd::normalized(rd::magnitude(x), 0.0));
        }

        // (y − b)/a, arrondi une fois.
        constexpr double unshift(double y, double b, double a) noexcept
        {
            if (!rd::is_finite(y))
                return y / a;
            auto const [d, e] = rd::sd::two_sum(y, -b);
            if (!rd::is_finite(d))                                          // y − b déborde
                return y / a - b / a;
            if (d == 0)
                return 0.0;
            bool const negative = (d < 0) != (a < 0);
            double const r = rd::rounded(rd::normalized(rd::magnitude(d), d < 0 ? -e : e) / rd::magnitude(a));
            return negative ? -r : r;
        }
}
