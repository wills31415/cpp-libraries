#pragma once

// Les lois sur les nombres rigoureux (design/interfaces.md, décisions 67, 68 et 77 ; #109) : le
// premier argument d'une loi, RealType, est le corps de ses nombres réels (paramètres,
// probabilités, moments) ; wsl::rational ou wsl::real ici. Chaque fonction suit sa formule, sur les
// types de RealType et de ses arguments, résultat par clôture : ce qui reste dans ℚ reste rational
// (uniform<rational>.cdf(rational), binomial<double, rational>.pmf) ; exp, log… donnent un wsl::real. Un
// flottant en argument est refusé (décision 60). Hors du domaine (quantile hors de (0, 1),
// log_pdf hors du support) : std::domain_error (décisions 68 et 77). Une variable d'une loi
// rigoureuse se lit en réel exact (décision 79) : algorithme paresseux (uniforme, exponentielle,
// normale) ou inversion X = Q(U), U le réel uniforme de son flux.
//
// Écrites contre l'interface de wsl::rational et wsl::real sans les inclure (décision 74) : un
// résultat réel demande <wsl/numbers/real>.

#include <wsl/number.hpp>
#include <wsl/probability/detail/real_digits.hpp>

#include <concepts>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace wsl::probability::detail::rigorous
{
    template <class T>
    concept rigorous_real = std::same_as<T, wsl::rational> || std::same_as<T, wsl::real>;

    template <class P>
    using real_t = wsl::detail::numbers::dependent<P, wsl::real>;
    template <class P>
    using integer_t = wsl::detail::numbers::dependent<P, wsl::integer>;

    // Un argument exact : entier machine, wsl::integer, wsl::rational, wsl::real.
    template <class X>
    concept exact_argument = wsl::detail::numbers::machine_integer<std::remove_cvref_t<X>>
                          || std::same_as<std::remove_cvref_t<X>, wsl::integer> || std::same_as<std::remove_cvref_t<X>, wsl::rational>
                          || wsl::detail::numbers::is_real<X>;

    // Le type d'une formule rationnelle en P et X : rational si les deux restent dans ℚ, sinon real.
    template <class P, class X>
    using closure_t = std::conditional_t<std::same_as<P, wsl::rational> && !wsl::detail::numbers::is_real<X>, P, real_t<P>>;

    template <class T>
    inline constexpr bool always_false = false;

    // Une comparaison tranchée (bool pour ℚ ; wsl::tribool pour ℝ, qui lève wsl::undecidable).
    template <class B>
    constexpr bool decided(B const& b)
    {
        return static_cast<bool>(b);
    }

    template <class P>
    void check_probability(P const& p, char const* message)
    {
        if (decided(p < P(0)) || decided(P(1) < p))
            throw std::domain_error(message);
    }
    // p ∈ (0, 1) : le domaine des quantiles (décision 68).
    template <class X>
    void check_open_probability(X const& p, char const* law)
    {
        if (decided(p <= X(0)) || decided(X(1) <= p))
            throw std::domain_error(std::string("wsl::probability::laws::") + law + " : quantile hors de (0, 1)");
    }

    // x^k, k entier ≥ 0, par carrés successifs (exact dans ℚ ; x = 0 permis).
    template <class T>
    T power(T x, std::int64_t k)
    {
        T r(1);
        while (k > 0)
        {
            if (k & 1)
                r = r * x;
            x = x * x;
            k >>= 1;
        }
        return r;
    }

    // Le plus petit k de [low, high] tel que cdf(k) ≥ p (quantile d'une loi entière, Q(p) =
    // inf{k : F(k) ≥ p}) ; high = −1 : non borné (recherche exponentielle).
    template <class I, class F, class X>
    I discrete_quantile(F const& cdf, I low, I high, X const& p)
    {
        if (high < low)
        {
            I step = 1;
            high = low;
            while (!decided(cdf(high) >= p))
            {
                low = high + 1;
                high = high + step;
                step = step * 2;
            }
        }
        while (low < high)
        {
            I const middle = low + (high - low) / 2;
            if (decided(cdf(middle) >= p))
                high = middle;
            else
                low = middle + 1;
        }
        return low;
    }

    // Le réel uniforme U du flux d'une variable (décision 79) : inversion X = Q(U), comparaisons
    // décidées presque sûrement.
    template <class G>
    wsl::real uniform_of(G const& g)
    {
        return real_draws::uniform(real_draws::stream_state(g));
    }
    // Le réel paresseux V tiré dans le flux g, ses chiffres suivants lus dans le même flux.
    template <class G>
    wsl::real lazy_of(random::detail::lazy_real const& v, G const& g)
    {
        return real_draws::lazy_value(v, v.fraction.size(), real_draws::stream_state(g));
    }
}
