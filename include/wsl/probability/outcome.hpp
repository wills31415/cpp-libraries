#pragma once

// Une issue ω de l'espace Ω des variables aléatoires (design/interfaces.md, décisions 72 et 77 ;
// #111). Ω est un produit de facteurs indépendants, un par variable de base ; une issue en fixe
// tous les facteurs à la fois. Elle prend un nombre fixe de mots sur le générateur (deux), puis
// chaque variable de base tire dans son propre flux à compteur (philox4x64, clé de l'issue,
// compteur de départ fixé par l'identité de la variable) : l'ordre des lectures ne compte pas.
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

        // Le flux de la variable de base d'identité id dans cette issue : 2^128 mots, disjoints
        // de ceux des autres identités.
        constexpr random::engines::philox4x64 stream(std::uint64_t id) const noexcept
        {
            return random::engines::philox4x64(key_, {0, 0, id, 0});
        }

        friend constexpr bool operator==(outcome const&, outcome const&) = default;

    private:
        std::array<std::uint64_t, 2> key_;
    };
}
