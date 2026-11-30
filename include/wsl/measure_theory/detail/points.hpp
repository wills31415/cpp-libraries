#pragma once

// Outils internes de measure_theory : points de ℝⁿ (décision 53, point 5) et dimension fixée
// dans le type ou portée par l'objet (décision 55, point 3).

#include <wsl/modes.hpp>

#include <array>
#include <cstddef>
#include <span>
#include <type_traits>
#include <vector>

namespace wsl::inline WSL_DEFAULTS::measure_theory::detail
{
    // Points de dimension N (std::array) ou lue à l'exécution (std::vector).
    template <class T, std::size_t N>
    using vector_of = std::conditional_t<N == std::dynamic_extent, std::vector<T>, std::array<T, N>>;

    template <class T, std::size_t N>
    constexpr vector_of<T, N> make_vector(std::size_t n)
    {
        if constexpr (N == std::dynamic_extent)
            return vector_of<T, N>(n);
        else
            return vector_of<T, N>{};
    }

    // Dimension : dans le type (rien n'est stocké) ou dans l'objet, comme std::span.
    template <std::size_t N>
    struct extent
    {
        constexpr extent() noexcept = default;
        constexpr explicit extent(std::size_t) noexcept {}
        static constexpr std::size_t dimension() noexcept { return N; }
        friend constexpr bool operator==(extent const&, extent const&) noexcept = default;
    };
    template <>
    struct extent<std::dynamic_extent>
    {
        constexpr explicit extent(std::size_t n) noexcept : n_(n) {}
        constexpr std::size_t dimension() const noexcept { return n_; }
        friend constexpr bool operator==(extent const&, extent const&) noexcept = default;

    private:
        std::size_t n_;
    };

    // Le même modèle d'intervalle (I<T> : lower, upper), pour d'autres points : le support d'une
    // construction a la forme de celui de ses composants, sans nommer leur type.
    template <class I, class T>
    struct rebind_interval;
    template <template <class> class I, class U, class T>
    struct rebind_interval<I<U>, T>
    {
        using type = I<T>;
    };
    template <class I, class T>
    using rebind_interval_t = typename rebind_interval<I, T>::type;
}
