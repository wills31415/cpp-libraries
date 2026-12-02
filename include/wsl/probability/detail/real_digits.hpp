#pragma once

// Réels tirés dans un flux à compteur (design/interfaces.md, décisions 78 et 79 ; #111) : le flux
// d'une variable est un SplitMix64, dont le k-ième mot après l'état s vaut mix(s + (k + 1) γ), une
// fonction pure de k ; un réel paresseux (entier + 0,f₀f₁… en base 2⁶⁴) y lit ses chiffres suivants.

#include <wsl/numbers/integer.hpp>
#include <wsl/numbers/rational.hpp>
#include <wsl/numbers/real.hpp>
#include <wsl/random/detail/lazy.hpp>
#include <wsl/random/engines.hpp>

#include <concepts>
#include <cstdint>
#include <vector>

namespace wsl::probability::detail::real_draws
{
    constexpr std::uint64_t splitmix_word(std::uint64_t state, std::uint64_t k) noexcept
    {
        std::uint64_t z = state + (k + 1) * 0x9e3779b97f4a7c15;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9;
        z = (z ^ (z >> 27)) * 0x94d049bb133111eb;
        return z ^ (z >> 31);
    }

    // Le réel uniforme sur [0, 1] dont les chiffres sont les mots du flux après l'état s.
    inline wsl::real uniform(std::uint64_t state)
    {
        return wsl::real::from_digits([state](std::uint64_t k) { return splitmix_word(state, k); });
    }

    inline wsl::integer to_integer(random::detail::big const& m)
    {
        wsl::integer r;
        int const words = (m.bit_length() + 63) / 64;
        for (int i = words - 1; i >= 0; --i)
            r = r * wsl::integer(2).pow(64) + wsl::integer(m.bits_at(64 * i));
        return r;
    }
    inline wsl::real power_of_two(std::int64_t e)
    {
        auto const p = wsl::integer(2).pow(static_cast<unsigned>(e < 0 ? -e : e));
        return e >= 0 ? wsl::real(p) : wsl::real(wsl::rational(wsl::integer(1), p));
    }
    inline wsl::real to_real(double x) { return wsl::real(x); }

    // V = entier + 0,f₀f₁… : les size mots tirés avec V, puis ceux du flux après l'état du tirage
    // (les mêmes que ceux d'un raffinement ultérieur dans ce flux).
    inline wsl::real lazy_value(random::detail::lazy_real const& v, int size, std::uint64_t state_after)
    {
        std::vector<std::uint64_t> drawn;
        for (int i = 0; i < size; ++i)
            drawn.push_back(v.fraction.word(i));
        auto const fraction = wsl::real::from_digits([drawn, state_after](std::uint64_t k) {
            return k < drawn.size() ? drawn[k] : splitmix_word(state_after, k - drawn.size());
        });
        return wsl::real(wsl::integer(v.integer)) + fraction;
    }


    // Le flux d'une variable (SplitMix64 à compteur) : son état ; un autre générateur n'a pas de
    // chiffres rejouables (décision 79).
    template <class G>
    std::uint64_t stream_state(G const& g)
    {
        static_assert(std::same_as<G, random::engines::splitmix64>,
                      "wsl::probability : une loi rigoureuse se tire par une variable (proba::variable X{P}; X(g))");
        return g.state();
    }
}
