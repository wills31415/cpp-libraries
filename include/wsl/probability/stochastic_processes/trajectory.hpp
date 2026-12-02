#pragma once

#include <wsl/probability/detail/real_digits.hpp>
#include <wsl/random/engines.hpp>
#include <cstdint>
#include <vector>

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>

// Processus aléatoires : trajectoires paresseuses (voir design/random.md §14).
//
//   proba::variable X{P};  X(w)[k], X(w).count(t), X(w).at_time(t)   (décision 73)
//
// Un processus P fournit un « marcheur » (P.walker()), objet qui tire l'état initial
// (first(g)) puis chaque état suivant (next(g)). trajectory(P, g) en fait une vue
// std::ranges (input_range, infinie) qui tient le moteur par référence : il doit lui
// survivre, et elle l'avance.
//
// Contrat de reproductibilité : la valeur d'indice k ne dépend que de l'état initial du
// moteur et de k ; une valeur n'est tirée qu'au moment où on la lit (déréférencement),
// jamais par avance : views::take(k) consomme exactement ce que demandent les k valeurs,
// et tronquer une trajectoire ne change pas les valeurs gardées. Les restrictions finies
// (P.steps(n)…) sont des lois ordinaires dont le tirage suit le même marcheur : leurs
// valeurs sont les n + 1 premières de la trajectoire.

#include <wsl/probability/law.hpp>

#include <concepts>
#include <cstddef>
#include <iterator>
#include <random>
#include <ranges>
#include <type_traits>
#include <utility>

namespace wsl::probability::stochastic_processes
{
    template <class W, std::uniform_random_bit_generator G>
    class process_view : public std::ranges::view_interface<process_view<W, G>>
    {
    public:
        using value_type = std::remove_cvref_t<decltype(std::declval<W&>().first(std::declval<G&>()))>;

        constexpr process_view(W walker, G& g) : walker_(std::move(walker)), g_(&g) {}

        class iterator
        {
        public:
            using value_type = typename process_view::value_type;
            using difference_type = std::ptrdiff_t;
            using iterator_concept = std::input_iterator_tag;

            constexpr iterator() = default;
            constexpr explicit iterator(process_view* v) : v_(v) {}

            constexpr value_type const& operator*() const { return v_->current(); }
            constexpr iterator& operator++()
            {
                v_->advance();
                return *this;
            }
            constexpr void operator++(int) { ++*this; }

            friend constexpr bool operator==(iterator const&, std::unreachable_sentinel_t) noexcept { return false; }

        private:
            process_view* v_ = nullptr;
        };

        constexpr iterator begin() { return iterator(this); }
        constexpr std::unreachable_sentinel_t end() const noexcept { return {}; }

    private:
        // L'état d'indice courant, tiré au premier accès.
        constexpr value_type const& current()
        {
            if (!started_)
            {
                state_ = walker_.first(*g_);
                started_ = true;
                pending_ = 0;
            }
            while (pending_ > 0)
            {
                state_ = walker_.next(*g_);
                --pending_;
            }
            return state_;
        }
        // Passer à l'indice suivant : rien n'est tiré avant la lecture.
        constexpr void advance()
        {
            if (!started_)
            {
                state_ = walker_.first(*g_);                                // l'état suivant dépend de lui
                started_ = true;
            }
            else if (pending_ > 0)
            {
                state_ = walker_.next(*g_);
                --pending_;
            }
            ++pending_;
        }

        W walker_;
        G* g_;
        value_type state_{};
        bool started_ = false;
        std::size_t pending_ = 0;
    };

    // La trajectoire d'une issue ω pour un processus à marcheur (décision 73) : l'état d'indice k
    // ne dépend que de ω et de k (pas k tiré dans un sous-flux à la clé k du flux de la variable),
    // calculé à la demande et gardé ; convention càdlàg pour les processus à sauts (décision 81) :
    // at_time(t), la valeur au dernier saut d'instant <= t ; count(t), le nombre de sauts <= t.
    template <class W>
    class sequential_path
    {
    public:
        using state_type = std::remove_cvref_t<decltype(std::declval<W&>().first(std::declval<random::engines::splitmix64&>()))>;

        sequential_path(W walker, std::uint64_t state) : walker_(std::move(walker)), state_(state) {}

        // L'état d'indice k (k = 0 : l'état initial, ou le premier saut).
        state_type const& operator[](std::size_t k) const
        {
            while (states_.size() <= k)
            {
                auto step = stream(states_.size());
                states_.push_back(states_.empty() ? walker_.first(step) : walker_.next(step));
            }
            return states_[k];
        }
        // Processus de comptage (états : instants des sauts) : N(t) = #{k : T_k <= t}.
        std::size_t count(double t) const
            requires std::floating_point<state_type>
        {
            std::size_t k = 0;
            while ((*this)[k] <= t)
                ++k;
            return k;
        }
        // Processus à sauts (états : (instant, valeur)) : la valeur au dernier saut d'instant <= t.
        auto at_time(double t) const
            requires requires(state_type const& x) { x.first; x.second; }
        {
            std::size_t k = 0;
            while ((*this)[k + 1].first <= t)
                ++k;
            return (*this)[k].second;
        }

    private:
        random::engines::splitmix64 stream(std::uint64_t k) const
        {
            std::uint64_t z = state_ ^ (k * 0x9e3779b97f4a7c15 + 0x632be59bd9b4e019);
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9;
            z = (z ^ (z >> 27)) * 0x94d049bb133111eb;
            return random::engines::splitmix64(z ^ (z >> 31));
        }
        mutable W walker_;
        std::uint64_t state_;
        mutable std::vector<state_type> states_;
    };

}

namespace wsl::probability::detail
{
    // Trajectoire paresseuse de P, tirée sur g (interne, décision 73 : un processus se lit comme
    // une variable, proba::variable X{P}; X(w)).
    template <class P, std::uniform_random_bit_generator G>
    constexpr auto trajectory(P const& process, G& g)
    {
        return stochastic_processes::process_view<decltype(process.walker()), G>(process.walker(), g);
    }
}

namespace wsl::probability::stochastic_processes
{

}

// Outils internes : dans wsl::probability::detail (un seul « detail » visible depuis probability).
namespace wsl::probability::detail
{
        // Marcheur des tirages indépendants : chaque état est un tirage de la loi.
        template <class L>
        struct sample_walker
        {
            L law;
            template <class G>
            constexpr auto first(G& g) const
            {
                return detail::native_sample(law, g);
            }
            template <class G>
            constexpr auto next(G& g) const
            {
                return detail::native_sample(law, g);
            }
        };
}

namespace wsl::probability::stochastic_processes
{

    // Tirages indépendants de X, en vue paresseuse (même contrat que trajectory : une valeur
    // n'est tirée qu'à la lecture ; les n premières valeurs sont celles de n appels
    // sample(X, g) successifs).
    //
    //   for (double x : wsl::probability::samples(X, g) | std::views::take(1000)) …
    template <class L, std::uniform_random_bit_generator G>
        requires samplable<L, G>
    constexpr auto samples(L const& law, G& g)
    {
        return process_view<detail::sample_walker<L>, G>(detail::sample_walker<L>{law}, g);
    }

    template <class P>
    concept stochastic_process = requires(P const& p, std::mt19937_64& g) {
        typename P::state_type;
        { wsl::probability::detail::trajectory(p, g) } -> std::ranges::input_range;
    };
}
