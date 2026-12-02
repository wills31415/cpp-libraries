#pragma once

// Le générateur du fil courant (design/interfaces.md, décisions 72 et 77 ; #111) : la commodité
// X() des variables aléatoires. Un xoshiro256pp par fil (thread_local, sans verrou), créé au premier
// usage dans le fil, de graine mix(graine globale, rang du fil) : le premier fil qui s'en sert a le
// rang 0. Reproductible dans un programme à un seul fil (wsl::random::seed(n)) ; avec plusieurs fils,
// les rangs suivent l'ordonnanceur : juste en loi seulement (critère de reproductibilité, décision
// 77). Les fonctions de la bibliothèque prennent toujours un générateur g.
//
//   wsl::random::seed(42);
//   X();  Z();                    // = X(wsl::random::thread_generator())…

#include <wsl/random/engines.hpp>

#include <atomic>
#include <cstdint>

namespace wsl::random
{
    namespace detail
    {
        inline std::atomic<std::uint64_t>& global_seed() noexcept
        {
            static std::atomic<std::uint64_t> seed{0x5eed'2026'1202'0001};
            return seed;
        }
        inline std::uint64_t next_thread_rank() noexcept
        {
            static std::atomic<std::uint64_t> rank{0};
            return rank.fetch_add(1, std::memory_order_relaxed);
        }
        // SplitMix64 : graine d'un fil à partir de la graine globale et de son rang.
        constexpr std::uint64_t thread_seed(std::uint64_t seed, std::uint64_t rank) noexcept
        {
            std::uint64_t z = seed + (rank + 1) * 0x9e3779b97f4a7c15;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9;
            z = (z ^ (z >> 27)) * 0x94d049bb133111eb;
            return z ^ (z >> 31);
        }
        struct thread_state
        {
            std::uint64_t rank = next_thread_rank();
            engines::xoshiro256pp generator{thread_seed(global_seed().load(std::memory_order_relaxed), rank)};
        };
        inline thread_state& this_thread_state()
        {
            thread_local thread_state state;
            return state;
        }
    }

    // Le générateur du fil courant.
    inline engines::xoshiro256pp& thread_generator() { return detail::this_thread_state().generator; }

    // Fixe la graine globale et réensemence le générateur du fil courant (et ceux des fils qui
    // s'en serviront ensuite).
    inline void seed(std::uint64_t n)
    {
        detail::global_seed().store(n, std::memory_order_relaxed);
        auto& state = detail::this_thread_state();
        state.generator = engines::xoshiro256pp(detail::thread_seed(n, state.rank));
    }
}
