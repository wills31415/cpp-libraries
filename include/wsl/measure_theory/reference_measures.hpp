#pragma once

// Mesures de référence (design/interfaces.md, décision 55, provisoire) : la densité d'une
// mesure est sa dérivée de Radon–Nikodym par rapport à l'une d'elles. Chacune est un objet,
// de type suffixé _measure ; une mesure de référence est sa propre référence.
//
//   meas::lebesgue                          // lebesgue_measure<double>{} : λ sur ℝ
//   meas::lebesgue_measure<float>{}         // λ sur float
//   meas::counting_measure<int>{}           // comptage (entiers, permutations, graphes…)
//   meas::dirac(2.5)                        // dirac_measure<double> : δ₂,₅ (sa propre référence)
//   meas::tensor_power<3>(meas::lebesgue)   // λ³ (<wsl/measure_theory/tensor_power>)
//   meas::sphere_surface<3>()               // σ sur S², points std::array<double, 3>
//   meas::sphere_surface(n)                 // σ sur Sⁿ⁻¹, points std::vector<double>
//   meas::simplex<3>()                      // mesure du simplexe de ℝ³ (convention ci-dessous)
//
// Dimension (décision 55, point 3) : fixée, dans le type (rien n'est stocké) ; lue à
// l'exécution, portée par l'objet, comme std::span.
//
// Provisoire : à terme, la surface de la sphère sera la mesure de Hausdorff de dimension n − 1
// restreinte à Sⁿ⁻¹, et le simplexe et les espaces de matrices des images de mesures de
// Lebesgue par des cartes, quand les domaines des ensembles et de la géométrie existeront ;
// leur redéfinition ne changera pas les valeurs.

#include <wsl/measure_theory/detail/construction.hpp>
#include <wsl/measure_theory/detail/points.hpp>
#include <wsl/modes.hpp>

#include <cstddef>
#include <concepts>
#include <limits>
#include <stdexcept>
#include <span>
#include <type_traits>
#include <utility>

namespace wsl::inline WSL_DEFAULTS::measure_theory
{
    // Mesure de Lebesgue sur la droite réelle (T : float, double, long double). Pour ℝⁿ :
    // tensor_power<n>(lebesgue).
    template <class T>
        requires std::is_floating_point_v<T>
    struct lebesgue_measure
    {
        using value_type = T;
        constexpr lebesgue_measure reference_measure() const noexcept { return *this; }
        constexpr double total_mass() const noexcept { return std::numeric_limits<double>::infinity(); }
        // dλ/dλ = 1.
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double density(T, Mode...) const noexcept { return 1; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double log_density(T, Mode...) const noexcept { return 0; }
        friend constexpr bool operator==(lebesgue_measure, lebesgue_measure) noexcept = default;
    };
    inline constexpr lebesgue_measure<double> lebesgue{};

    // Mesure de comptage sur T : la masse d'un ensemble est son nombre de points.
    template <class T>
    struct counting_measure
    {
        using value_type = T;
        constexpr counting_measure reference_measure() const noexcept { return *this; }
        // dc/dc = 1.
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double density(T const&, Mode...) const noexcept { return 1; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double log_density(T const&, Mode...) const noexcept { return 0; }
        friend constexpr bool operator==(counting_measure, counting_measure) noexcept = default;
    };

    // Mesure de Dirac δₓ : masse 1 en x. Sa propre référence (décision 56 : elle n'est pas le
    // comptage, c = Σ δ_y), de densité 1{y = x} ; une loi à atome en a a pour référence λ + δₐ,
    // σ-finie (le comptage sur ℝ ne l'est pas).
    //
    // Contexte (décision 56) : une même mesure lue dans une autre théorie. dirac_measure<T> est la
    // mesure de Dirac ; dirac_measure<T, proba::domain> (proba::laws::dirac) la loi de Dirac,
    // avec les membres d'une loi. Une définition, un nom ; égalité et conversions entre contextes ;
    // la référence est toujours la mesure.
    template <class T, class Context = void>
    class dirac_measure : public detail::extension_of<Context, dirac_measure<T, Context>>::type
    {
    public:
        using value_type = T;
        struct parameters
        {
            T point;
        };

        constexpr explicit dirac_measure(T const& x) : x_(x) {}
        constexpr dirac_measure(parameters p) : x_(p.point) {}
        template <class C>
            requires(!std::same_as<C, Context>)
        constexpr dirac_measure(dirac_measure<T, C> const& m) : x_(m.point()) {}

        constexpr T const& point() const noexcept { return x_; }
        constexpr dirac_measure<T> reference_measure() const { return dirac_measure<T>(x_); }
        constexpr double total_mass() const noexcept { return 1; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double density(T const& y, Mode...) const { return y == x_ ? 1.0 : 0.0; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double log_density(T const& y, Mode...) const { return y == x_ ? 0.0 : -std::numeric_limits<double>::infinity(); }

        template <class C>
        constexpr bool operator==(dirac_measure<T, C> const& m) const { return x_ == m.point(); }

    private:
        T x_;
    };

    namespace detail::cpo
    {
        struct dirac_fn
        {
            template <class T>
            constexpr dirac_measure<std::remove_cvref_t<T>> operator()(T&& x) const
            {
                return dirac_measure<std::remove_cvref_t<T>>(std::forward<T>(x));
            }
        };
    }
    inline namespace operations
    {
        inline constexpr detail::cpo::dirac_fn dirac{};
    }

    // Mesure de surface σ de la sphère unité Sⁿ⁻¹ ⊂ ℝⁿ (mesure de Hausdorff de dimension n − 1) ;
    // points : ceux de ℝⁿ ; σ(Sⁿ⁻¹) = 2π^{n/2}/Γ(n/2).
    template <class T, std::size_t N = std::dynamic_extent>
        requires std::is_floating_point_v<T>
    class sphere_surface_measure : public detail::extent<N>
    {
    public:
        using value_type = detail::vector_of<T, N>;

        constexpr sphere_surface_measure() noexcept requires(N != std::dynamic_extent) = default;
        constexpr explicit sphere_surface_measure(std::size_t n) noexcept requires(N == std::dynamic_extent) : detail::extent<N>(n) {}

        constexpr sphere_surface_measure reference_measure() const noexcept { return *this; }
        friend constexpr bool operator==(sphere_surface_measure const&, sphere_surface_measure const&) noexcept = default;
    };

    // Mesure du simplexe {x ∈ ℝⁿ : xᵢ >= 0, Σ xᵢ = 1} : par convention (celle de la loi de
    // Dirichlet), image de λⁿ⁻¹ par (x₁, …, xₙ₋₁) ↦ (x₁, …, xₙ₋₁, 1 − Σ xᵢ) ; elle vaut 1/√n fois
    // la mesure de Hausdorff de dimension n − 1 du simplexe. Masse 1/(n − 1)!.
    template <class T, std::size_t N = std::dynamic_extent>
        requires std::is_floating_point_v<T>
    class simplex_measure : public detail::extent<N>
    {
    public:
        using value_type = detail::vector_of<T, N>;

        constexpr simplex_measure() noexcept requires(N != std::dynamic_extent) = default;
        constexpr explicit simplex_measure(std::size_t n) noexcept requires(N == std::dynamic_extent) : detail::extent<N>(n) {}

        constexpr simplex_measure reference_measure() const noexcept { return *this; }
        friend constexpr bool operator==(simplex_measure const&, simplex_measure const&) noexcept = default;
    };

    // Mesure de Lebesgue sur les matrices réelles symétriques n × n, par convention (Muirhead,
    // Aspects of Multivariate Statistical Theory, 1982, §2.1) Π_{i<=j} dXᵢⱼ sur les coefficients
    // du triangle supérieur. V : le type des matrices (pas encore de type de matrices dans
    // meas : design/algebra.md).
    template <class V, std::size_t N = std::dynamic_extent>
    class symmetric_matrices_measure : public detail::extent<N>
    {
    public:
        using value_type = V;

        constexpr symmetric_matrices_measure() noexcept requires(N != std::dynamic_extent) = default;
        constexpr explicit symmetric_matrices_measure(std::size_t n) noexcept requires(N == std::dynamic_extent) : detail::extent<N>(n) {}

        constexpr symmetric_matrices_measure reference_measure() const noexcept { return *this; }
        friend constexpr bool operator==(symmetric_matrices_measure const&, symmetric_matrices_measure const&) noexcept = default;
    };

    // Mesure de Lebesgue sur les matrices hermitiennes n × n, par convention
    // Π dXᵢᵢ Π_{i<j} d Re Xᵢⱼ d Im Xᵢⱼ.
    template <class V, std::size_t N = std::dynamic_extent>
    class hermitian_matrices_measure : public detail::extent<N>
    {
    public:
        using value_type = V;

        constexpr hermitian_matrices_measure() noexcept requires(N != std::dynamic_extent) = default;
        constexpr explicit hermitian_matrices_measure(std::size_t n) noexcept requires(N == std::dynamic_extent) : detail::extent<N>(n) {}

        constexpr hermitian_matrices_measure reference_measure() const noexcept { return *this; }
        friend constexpr bool operator==(hermitian_matrices_measure const&, hermitian_matrices_measure const&) noexcept = default;
    };

    namespace detail
    {
        template <std::size_t N>
        constexpr std::size_t checked_dimension(std::size_t n)
        {
            if (n == 0 || (N != std::dynamic_extent && n != N))
                throw std::domain_error("wsl::measure_theory : dimension invalide");
            return n;
        }
    }

    // Mesure de Haar normalisée (masse 1) du groupe orthogonal O(n) : sur un groupe compact, la
    // mesure de Haar n'est unique qu'à un facteur près, et la normalisée est l'unique probabilité
    // invariante (décision 56). V : le type des matrices (pas encore de groupes ni de matrices dans
    // meas). Provisoire : à terme meas::haar(G). Contexte : proba::laws::uniform_orthogonal_group.
    template <class V, std::size_t N = std::dynamic_extent, class Context = void>
    class orthogonal_group_haar_measure : public detail::extension_of<Context, orthogonal_group_haar_measure<V, N, Context>>::type,
                                          public detail::extent<N>
    {
    public:
        using value_type = V;
        struct parameters
        {
            std::size_t dimension;
        };

        constexpr orthogonal_group_haar_measure() noexcept requires(N != std::dynamic_extent) = default;
        constexpr explicit orthogonal_group_haar_measure(std::size_t n) requires(N == std::dynamic_extent) : detail::extent<N>(detail::checked_dimension<N>(n)) {}
        constexpr orthogonal_group_haar_measure(parameters p) : detail::extent<N>(detail::checked_dimension<N>(p.dimension)) {}
        template <class C>
            requires(!std::same_as<C, Context>)
        constexpr orthogonal_group_haar_measure(orthogonal_group_haar_measure<V, N, C> const& m) : detail::extent<N>(m.dimension()) {}

        using detail::extent<N>::dimension;
        constexpr orthogonal_group_haar_measure<V, N> reference_measure() const { return orthogonal_group_haar_measure<V, N>(typename orthogonal_group_haar_measure<V, N>::parameters{dimension()}); }
        constexpr double total_mass() const noexcept { return 1; }
        // Par rapport à elle-même.
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double density(V const&, Mode...) const noexcept { return 1; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double log_density(V const&, Mode...) const noexcept { return 0; }

        template <class C>
        constexpr bool operator==(orthogonal_group_haar_measure<V, N, C> const& m) const noexcept { return dimension() == m.dimension(); }
    };

    // Mesure de Haar normalisée du groupe unitaire U(n) ; mêmes conventions.
    template <class V, std::size_t N = std::dynamic_extent, class Context = void>
    class unitary_group_haar_measure : public detail::extension_of<Context, unitary_group_haar_measure<V, N, Context>>::type,
                                       public detail::extent<N>
    {
    public:
        using value_type = V;
        struct parameters
        {
            std::size_t dimension;
        };

        constexpr unitary_group_haar_measure() noexcept requires(N != std::dynamic_extent) = default;
        constexpr explicit unitary_group_haar_measure(std::size_t n) requires(N == std::dynamic_extent) : detail::extent<N>(detail::checked_dimension<N>(n)) {}
        constexpr unitary_group_haar_measure(parameters p) : detail::extent<N>(detail::checked_dimension<N>(p.dimension)) {}
        template <class C>
            requires(!std::same_as<C, Context>)
        constexpr unitary_group_haar_measure(unitary_group_haar_measure<V, N, C> const& m) : detail::extent<N>(m.dimension()) {}

        using detail::extent<N>::dimension;
        constexpr unitary_group_haar_measure<V, N> reference_measure() const { return unitary_group_haar_measure<V, N>(typename unitary_group_haar_measure<V, N>::parameters{dimension()}); }
        constexpr double total_mass() const noexcept { return 1; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double density(V const&, Mode...) const noexcept { return 1; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double log_density(V const&, Mode...) const noexcept { return 0; }

        template <class C>
        constexpr bool operator==(unitary_group_haar_measure<V, N, C> const& m) const noexcept { return dimension() == m.dimension(); }
    };

    // σ sur Sᴺ⁻¹ (dimension fixée) ou Sⁿ⁻¹ (lue à l'exécution).
    template <std::size_t N, class T = double>
        requires(N != std::dynamic_extent)
    constexpr sphere_surface_measure<T, N> sphere_surface() noexcept
    {
        return {};
    }
    template <class T = double>
    constexpr sphere_surface_measure<T> sphere_surface(std::size_t n) noexcept
    {
        return sphere_surface_measure<T>(n);
    }

    // Mesure du simplexe de ℝᴺ ou de ℝⁿ.
    template <std::size_t N, class T = double>
        requires(N != std::dynamic_extent)
    constexpr simplex_measure<T, N> simplex() noexcept
    {
        return {};
    }
    template <class T = double>
    constexpr simplex_measure<T> simplex(std::size_t n) noexcept
    {
        return simplex_measure<T>(n);
    }
}
