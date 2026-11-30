#pragma once

// Outils internes des constructions de measure_theory (décisions 53 et 54) : propagation du
// tirage de wsl::probability sans le nommer (membres sample(g), sample(g, approximate),
// sampling), appel M(g, étiquettes…), produits et sommes de valeurs des composantes arrondis
// une fois.

#include <wsl/measure_theory/measure.hpp>
#include <wsl/modes.hpp>
#include <wsl/random/detail/arithmetic.hpp>

#include <concepts>
#include <cstddef>
#include <random>
#include <type_traits>
#include <vector>

namespace wsl::inline WSL_DEFAULTS::measure_theory::detail
{
    namespace rd = wsl::random::detail;

    // Exactitude du tirage : le membre statique sampling d'une loi, dont le type (énumération à
    // énumérateurs exact et approximate) reste celui des composantes.
    template <class M>
    concept has_sampling = requires {
        M::sampling;
        std::remove_cvref_t<decltype(M::sampling)>::exact;
        std::remove_cvref_t<decltype(M::sampling)>::approximate;
    };
    template <class M>
    using sampling_type = std::remove_cvref_t<decltype(M::sampling)>;

    // Une construction se tire exactement si chacune de ses composantes se tire exactement.
    template <class... M>
    struct sampling_base
    {
        friend constexpr bool operator==(sampling_base, sampling_base) noexcept = default;
    };
    template <class M0, class... M>
        requires has_sampling<M0> && ((has_sampling<M> && std::same_as<sampling_type<M>, sampling_type<M0>>) && ...)
    struct sampling_base<M0, M...>
    {
        static constexpr sampling_type<M0> sampling =
            M0::sampling == sampling_type<M0>::exact && ((M::sampling == sampling_type<M0>::exact) && ...)
                ? sampling_type<M0>::exact
                : sampling_type<M0>::approximate;
        friend constexpr bool operator==(sampling_base, sampling_base) noexcept = default;
    };

    // Tirage natif (exact pour une loi exacte) et approché d'une composante, par ses membres.
    template <class M, class G>
    concept samplable = std::uniform_random_bit_generator<G> && requires(M const& m, G& g) { m.sample(g); };

    template <class M, class G>
    constexpr auto approximate_sample(M const& m, G& g)
    {
        if constexpr (requires { m.sample(g, approximate); })
            return m.sample(g, approximate);
        else
            return m.sample(g);
    }

    // M(g, étiquettes…), M(n, g, étiquettes…) : la règle de wsl::probability::sample (approché par
    // défaut ; exact sur wsl::exact, refusé à la compilation sans tirage exact).
    struct sampling_interface
    {
        template <class Self, std::uniform_random_bit_generator G, class... Mode>
            requires mode_set<Mode...> && samplable<Self, G>
        constexpr auto operator()(this Self const& self, G& g, Mode...)
        {
            if constexpr (std::same_as<algorithm_of<Mode...>, exact_t>)
            {
                static_assert(Self::sampling == sampling_type<Self>::exact,
                              "wsl::measure_theory : une composante n'a pas de tirage exact (wsl::exact refusé, "
                              "design/interfaces.md, décision 25)");
                return self.sample(g);
            }
            else
                return approximate_sample(self, g);
        }
        template <class Self, std::uniform_random_bit_generator G, class... Mode>
            requires mode_set<Mode...> && samplable<Self, G>
        constexpr auto operator()(this Self const& self, std::size_t n, G& g, Mode... m)
        {
            std::vector<std::remove_cvref_t<decltype(self(g, m...))>> out;
            out.reserve(n);
            for (std::size_t i = 0; i < n; ++i)
                out.push_back(self(g, m...));
            return out;
        }
        friend constexpr bool operator==(sampling_interface, sampling_interface) noexcept = default;
    };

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
