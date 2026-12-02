#pragma once

// Une issue ω de l'espace Ω des variables aléatoires (design/interfaces.md, décisions 72 et 77 ;
// #111). Ω est un produit de facteurs indépendants, un par variable de base ; une issue en fixe
// tous les facteurs à la fois. Elle prend un nombre fixe de mots sur le générateur (deux), puis
// chaque variable de base tire dans son propre flux à compteur : un SplitMix64 (Steele, Lea et
// Flood, 2014) de graine hachée de la clé de l'issue et de l'identité de la variable, son k-ième
// mot mix(graine + (k + 1) γ) (décision 78 : rapide, reproductible, X(g) = X(outcome(g))). L'ordre
// des lectures ne compte pas.
//
//   auto w = proba::outcome(g);
//   X(w); Z(w); (X - X)(w);       // la même issue : X a la même valeur partout, X − X = 0
//   X(g);                         // = X(proba::outcome(g)), une issue nouvelle
//
// Reproductible tant que l'ordre des appels qui consomment g est déterministe (décision 77).

#include <wsl/random/engines.hpp>
#include <wsl/random/thread_generator.hpp>
#include <wsl/random/uniform.hpp>

#include <array>
#include <concepts>
#include <cstdint>
#include <random>

namespace wsl::probability
{
    class outcome
    {
    public:
        // Deux mots de g : la clé de l'issue.
        template <std::uniform_random_bit_generator G>
        constexpr explicit outcome(G& g) : key_{random::random_bits(g), random::random_bits(g)}
        {
        }

        // Le flux de la variable de base d'identité id dans cette issue.
        constexpr random::engines::splitmix64 stream(std::uint64_t id) const noexcept
        {
            return random::engines::splitmix64(mix(key_[0] ^ mix(id * 0x9e3779b97f4a7c15 + key_[1])));
        }

        friend constexpr bool operator==(outcome const&, outcome const&) = default;

    private:
        static constexpr std::uint64_t mix(std::uint64_t z) noexcept
        {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9;
            z = (z ^ (z >> 27)) * 0x94d049bb133111eb;
            return z ^ (z >> 31);
        }
        std::array<std::uint64_t, 2> key_;
    };
}
