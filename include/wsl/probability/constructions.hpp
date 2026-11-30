#pragma once

// Les constructions de measure_theory vues par les probabilités (design/interfaces.md, décision
// 56). Une construction dont toutes les composantes sont des lois (produit, puissance tensorielle,
// image, convolution) appartient au domaine des probabilités : elle hérite de
// proba::domain::extension, qui lui donne les membres d'une loi (J(g), J.cdf(x), J.mean()…),
// calculés par les règles ci-dessous. Ce sont des théorèmes de probabilités sur ces mesures :
//   - produit μ₁ ⊗ … ⊗ μₙ : F(x) = Π Fᵢ(xᵢ), S(x) = Π Sᵢ(xᵢ) (répartition et survie jointes),
//     moyennes et variances composante par composante, entropie Σ Hᵢ ; tirage de chaque
//     composante dans l'ordre, exact si chacune l'est ;
//   - puissance tensorielle μ^⊗n : de même, entropie n·H ;
//   - image f#μ : f quelconque, tirage f(x) seul ; affine, F_X(z) ou S_X(z), z = (y − b)/a,
//     quantiles a·Q(p) + b, moments transformés (a·m + b, a²v, ±asymétrie, H + log|a|), ou ceux de
//     la famille quand l'identité tient ; monotone, F(f⁻¹(y)), f(Q(p)), médiane ; tirage approché ;
//   - convolution μ ∗ ν : cumulants (κ₁ à κ₄ s'ajoutent) ; discrète, répartition et survie par
//     convolution exacte, quantile exact ; continue, par l'identité conditionnelle (NaN, ou
//     std::domain_error pour un quantile, quand elle échoue) ; tirage x + y, exact pour deux lois
//     discrètes exactes.
// pdf et pmf : la densité de measure_theory, quand la référence est de type Lebesgue (λ, λⁿ,
// produits) ou comptage.

#include <wsl/measure_theory/convolution.hpp>
#include <wsl/measure_theory/product.hpp>
#include <wsl/measure_theory/pushforward.hpp>
#include <wsl/measure_theory/tensor_power.hpp>
#include <wsl/modes.hpp>
#include <wsl/probability/law.hpp>
#include <wsl/random/detail/arithmetic.hpp>
#include <wsl/random/detail/float_math.hpp>

#include <concepts>
#include <cstddef>
#include <functional>
#include <limits>
#include <random>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace wsl::inline WSL_DEFAULTS::probability::detail::rules
{
    namespace mt = measure_theory;
    namespace rd = random::detail;

    // ---- Exactitude du tirage ----------------------------------------------------------------
    template <class S>
    struct sampling_of;
    template <class... M>
    struct sampling_of<mt::product_measure<M...>>
    {
        static constexpr exactness value = ((M::sampling == exactness::exact) && ...) ? exactness::exact : exactness::approximate;
    };
    template <class M, std::size_t N>
    struct sampling_of<mt::tensor_power_measure<M, N>>
    {
        static constexpr exactness value = M::sampling;
    };
    template <class M, class F>
    struct sampling_of<mt::pushforward_measure<M, F>>
    {
        static constexpr exactness value = exactness::approximate;
    };
    template <class M1, class M2>
    struct sampling_of<mt::convolution_measure<M1, M2>>
    {
        static constexpr exactness value = !std::is_floating_point_v<typename M1::value_type> && M1::sampling == exactness::exact
                                                   && M2::sampling == exactness::exact
                                               ? exactness::exact
                                               : exactness::approximate;
    };

    // ---- Tirage : natif (exact pour une loi exacte) et approché -------------------------------
    struct native_t
    {
        template <class L, class G>
        constexpr auto operator()(L const& law, G& g) const { return detail::native_sample(law, g); }
    };
    struct approximate_t_
    {
        template <class L, class G>
        constexpr auto operator()(L const& law, G& g) const { return wsl::probability::sample(law, g, wsl::approximate); }
    };

    // Chaque composante, dans l'ordre (accolades : ordre d'évaluation garanti).
    template <class... M, class G, class D>
    constexpr auto draw(mt::product_measure<M...> const& s, G& g, D d)
    {
        using V = typename mt::product_measure<M...>::value_type;
        return std::apply([&](auto const&... c) { return V{d(c, g)...}; }, s.components());
    }
    // n tirages, dans l'ordre des coordonnées.
    template <class M, std::size_t N, class G, class D>
    constexpr auto draw(mt::tensor_power_measure<M, N> const& s, G& g, D d)
    {
        auto x = mt::detail::make_vector<typename M::value_type, N>(s.dimension());
        for (auto& v : x)
            v = d(s.base(), g);
        return x;
    }
    // f(x), arrondi de f.
    template <class M, class F, class G, class D>
    constexpr auto draw(mt::pushforward_measure<M, F> const& s, G& g, D d)
    {
        return s.image(d(s.base(), g));
    }
    // x + y, x et y tirés dans cet ordre.
    template <class M1, class M2, class G, class D>
    constexpr auto draw(mt::convolution_measure<M1, M2> const& s, G& g, D d)
    {
        using V = typename M1::value_type;
        V const a = d(s.first(), g);
        V const b = d(s.second(), g);
        return s.add(a, b);
    }

    // ---- Références de type Lebesgue ou comptage : pdf et pmf ---------------------------------
    template <class R>
    inline constexpr bool lebesgue_like = false;
    template <class T>
    inline constexpr bool lebesgue_like<mt::lebesgue_measure<T>> = true;
    template <class R, std::size_t N>
    inline constexpr bool lebesgue_like<mt::tensor_power_measure<R, N>> = lebesgue_like<R>;
    template <class... R>
    inline constexpr bool lebesgue_like<mt::product_measure<R...>> = (lebesgue_like<R> && ...);
    // Références atomiques : la densité y est la masse des singletons (pmf) ; comptage et Dirac.
    template <class R>
    inline constexpr bool counting_like = false;
    template <class T>
    inline constexpr bool counting_like<mt::counting_measure<T>> = true;
    template <class T>
    inline constexpr bool counting_like<mt::dirac_measure<T>> = true;
    template <class R, std::size_t N>
    inline constexpr bool counting_like<mt::tensor_power_measure<R, N>> = counting_like<R>;
    template <class... R>
    inline constexpr bool counting_like<mt::product_measure<R...>> = (counting_like<R> && ...);

    // ---- Mesures de measure_theory lues comme des lois (contexte, décision 56) ----------------
    // Règles d'une mesure « feuille » (Dirac, mesures de Haar normalisées…) : spécialisations de
    // leaf<S>, déclarées avec la loi (laws/dirac.hpp, laws/random_matrix.hpp).
    template <class S>
    struct leaf
    {
    };

    // ---- Produit et puissance tensorielle -----------------------------------------------------
    template <class... M, class F>
    constexpr double multiply(mt::product_measure<M...> const& s, typename mt::product_measure<M...>::value_type const& x, F f)
    {
        mt::detail::scaled_product p;
        [&]<std::size_t... I>(std::index_sequence<I...>) { (p.add(f(s.template component<I>(), std::get<I>(x))), ...); }(std::index_sequence_for<M...>{});
        return p.result();
    }
    template <class M, std::size_t N, class F>
    constexpr double multiply(mt::tensor_power_measure<M, N> const& s, typename mt::tensor_power_measure<M, N>::value_type const& x, F f)
    {
        if (x.size() != s.dimension())
            return std::numeric_limits<double>::quiet_NaN();
        mt::detail::scaled_product p;
        for (auto const& v : x)
            p.add(f(s.base(), v));
        return p.result();
    }

    // P(X₁ <= x₁, …) et P(X₁ > x₁, …)
    template <class S>
        requires requires(S const& s, typename S::value_type const& x) { multiply(s, x, [](auto const& c, auto const& v) { return double(wsl::probability::cdf(c, v, wsl::approximate)); }); }
    constexpr double cdf(S const& s, typename S::value_type const& x)
    {
        return multiply(s, x, [](auto const& c, auto const& v) { return double(wsl::probability::cdf(c, v, wsl::approximate)); });
    }
    template <class S>
        requires requires(S const& s, typename S::value_type const& x) { multiply(s, x, [](auto const& c, auto const& v) { return double(wsl::probability::ccdf(c, v, wsl::approximate)); }); }
    constexpr double ccdf(S const& s, typename S::value_type const& x)
    {
        return multiply(s, x, [](auto const& c, auto const& v) { return double(wsl::probability::ccdf(c, v, wsl::approximate)); });
    }

    // Structurelles (décision 57) : recopie des moyennes et variances des composantes, dans le
    // mode demandé ; exactes si celles de chaque composante le sont.
    template <class... M, class... Mode>
        requires mode_set<Mode...> && (requires(M const& c) { wsl::probability::mean(c, Mode{}...); } && ...)
    constexpr auto mean(mt::product_measure<M...> const& s, Mode... m)
    {
        return std::apply([&](auto const&... c) { return mt::detail::make_point(wsl::probability::mean(c, m...)...); }, s.components());
    }
    template <class... M, class... Mode>
        requires mode_set<Mode...> && (requires(M const& c) { wsl::probability::variance(c, Mode{}...); } && ...)
    constexpr auto variance(mt::product_measure<M...> const& s, Mode... m)
    {
        return std::apply([&](auto const&... c) { return mt::detail::make_point(wsl::probability::variance(c, m...)...); }, s.components());
    }
    // Σ H(μᵢ), en double-double ; type commun des entropies des composantes.
    template <class... M>
        requires(has_entropy<M> && ...)
    constexpr auto entropy(mt::product_measure<M...> const& s)
    {
        using R = std::common_type_t<decltype(wsl::probability::entropy(std::declval<M const&>(), wsl::approximate))...>;
        mt::detail::compensated_sum h;
        std::apply([&](auto const&... c) { (h.add(double(wsl::probability::entropy(c, wsl::approximate))), ...); }, s.components());
        return static_cast<R>(h.result());
    }

    template <class M, std::size_t N, class T>
    constexpr auto repeated(mt::tensor_power_measure<M, N> const& s, T const& v)
    {
        auto x = mt::detail::make_vector<T, N>(s.dimension());
        for (auto& c : x)
            c = v;
        return x;
    }
    template <class M, std::size_t N, class... Mode>
        requires mode_set<Mode...> && requires(M const& c) { wsl::probability::mean(c, Mode{}...); }
    constexpr auto mean(mt::tensor_power_measure<M, N> const& s, Mode... m) { return repeated(s, wsl::probability::mean(s.base(), m...)); }
    template <class M, std::size_t N, class... Mode>
        requires mode_set<Mode...> && requires(M const& c) { wsl::probability::variance(c, Mode{}...); }
    constexpr auto variance(mt::tensor_power_measure<M, N> const& s, Mode... m) { return repeated(s, wsl::probability::variance(s.base(), m...)); }
    // n·H, arrondi une fois.
    template <class M, std::size_t N>
        requires has_entropy<M>
    constexpr auto entropy(mt::tensor_power_measure<M, N> const& s)
    {
        using R = decltype(wsl::probability::entropy(s.base(), wsl::approximate));
        return static_cast<R>(double(s.dimension()) * double(wsl::probability::entropy(s.base(), wsl::approximate)));
    }

    // ---- Image affine -------------------------------------------------------------------------
    template <class M>
    using affine_image = mt::pushforward_measure<M, mt::affine_map>;

    template <class M>
        requires has_cdf<M> && has_ccdf<M>
    constexpr typename M::value_type cdf(affine_image<M> const& Y, typename M::value_type y)
    {
        if constexpr (mt::detail::conditionally_pushforward_closed<M, mt::affine_map>)
            if (Y.family())
                return wsl::probability::cdf(*Y.family(), y, wsl::approximate);
        auto const z = Y.preimage(y);
        return Y.scale() > 0 ? wsl::probability::cdf(Y.base(), z, wsl::approximate) : wsl::probability::ccdf(Y.base(), z, wsl::approximate);
    }
    template <class M>
        requires has_cdf<M> && has_ccdf<M>
    constexpr typename M::value_type ccdf(affine_image<M> const& Y, typename M::value_type y)
    {
        if constexpr (mt::detail::conditionally_pushforward_closed<M, mt::affine_map>)
            if (Y.family())
                return wsl::probability::ccdf(*Y.family(), y, wsl::approximate);
        auto const z = Y.preimage(y);
        return Y.scale() > 0 ? wsl::probability::ccdf(Y.base(), z, wsl::approximate) : wsl::probability::cdf(Y.base(), z, wsl::approximate);
    }
    template <class M>
        requires has_quantile<M> && has_cquantile<M>
    constexpr typename M::value_type quantile(affine_image<M> const& Y, double p)
    {
        if constexpr (mt::detail::conditionally_pushforward_closed<M, mt::affine_map>)
            if (Y.family())
                return wsl::probability::quantile(*Y.family(), p, wsl::approximate);
        return Y.image(Y.scale() > 0 ? wsl::probability::quantile(Y.base(), p, wsl::approximate) : wsl::probability::cquantile(Y.base(), p, wsl::approximate));
    }
    template <class M>
        requires has_quantile<M> && has_cquantile<M>
    constexpr typename M::value_type cquantile(affine_image<M> const& Y, double q)
    {
        if constexpr (mt::detail::conditionally_pushforward_closed<M, mt::affine_map>)
            if (Y.family())
                return wsl::probability::cquantile(*Y.family(), q, wsl::approximate);
        return Y.image(Y.scale() > 0 ? wsl::probability::cquantile(Y.base(), q, wsl::approximate) : wsl::probability::quantile(Y.base(), q, wsl::approximate));
    }

// Constante de la famille quand l'identité tient, sinon expr.
#define WSL_PROBA_FAMILY_OR(name, expr)                                                              \
    if constexpr (mt::detail::conditionally_pushforward_closed<M, mt::affine_map>)                   \
        if (Y.family())                                                                              \
            return wsl::probability::name(*Y.family(), wsl::approximate);                             \
    return expr;

    template <class M>
        requires has_mean<M>
    constexpr typename M::value_type mean(affine_image<M> const& Y) { WSL_PROBA_FAMILY_OR(mean, Y.image(wsl::probability::mean(Y.base(), wsl::approximate))) }
    template <class M>
        requires has_median<M>
    constexpr typename M::value_type median(affine_image<M> const& Y) { WSL_PROBA_FAMILY_OR(median, Y.image(wsl::probability::median(Y.base(), wsl::approximate))) }
    template <class M>
        requires has_mode<M>
    constexpr typename M::value_type mode(affine_image<M> const& Y) { WSL_PROBA_FAMILY_OR(mode, Y.image(wsl::probability::mode(Y.base(), wsl::approximate))) }
    // a² v, arrondi une fois.
    template <class M>
        requires has_variance<M>
    constexpr typename M::value_type variance(affine_image<M> const& Y)
    {
        using T = typename M::value_type;
        if constexpr (mt::detail::conditionally_pushforward_closed<M, mt::affine_map>)
            if (Y.family())
                return wsl::probability::variance(*Y.family(), wsl::approximate);
        double const v = wsl::probability::variance(Y.base(), wsl::approximate);
        if (!(v > 0) || !rd::is_finite(v))
            return static_cast<T>(v);
        rd::scaled const s = rd::normalized(rd::magnitude(Y.scale()), 0.0);
        return static_cast<T>(rd::rounded(s * s * rd::normalized(v, 0.0)));
    }
    template <class M>
        requires has_skewness<M>
    constexpr typename M::value_type skewness(affine_image<M> const& Y)
    {
        auto const s = wsl::probability::skewness(Y.base(), wsl::approximate);
        return Y.scale() > 0 || s == 0 ? s : -s;
    }
    template <class M>
        requires has_excess_kurtosis<M>
    constexpr typename M::value_type excess_kurtosis(affine_image<M> const& Y) { return wsl::probability::excess_kurtosis(Y.base(), wsl::approximate); }
    // H + log|a|.
    template <class M>
        requires has_entropy<M>
    constexpr typename M::value_type entropy(affine_image<M> const& Y)
    {
        using T = typename M::value_type;
        if constexpr (mt::detail::conditionally_pushforward_closed<M, mt::affine_map>)
            if (Y.family())
                return wsl::probability::entropy(*Y.family(), wsl::approximate);
        auto const h = rd::sum({double(wsl::probability::entropy(Y.base(), wsl::approximate)), 0.0}, rd::log_precise(rd::magnitude(Y.scale())));
        return static_cast<T>(h.hi + h.lo);
    }
#undef WSL_PROBA_FAMILY_OR

    // ---- Image monotone -----------------------------------------------------------------------
    template <class M, bool I, class F, class G, class D>
    using monotone_image = mt::pushforward_measure<M, mt::monotone_map<I, F, G, D>>;

    template <class M, bool I, class F, class G, class D>
        requires has_cdf<M> && has_ccdf<M>
    constexpr auto cdf(monotone_image<M, I, F, G, D> const& Y, typename monotone_image<M, I, F, G, D>::value_type y)
    {
        using V = typename monotone_image<M, I, F, G, D>::value_type;
        auto const x = Y.preimage(y);
        return static_cast<V>(I ? wsl::probability::cdf(Y.base(), x, wsl::approximate) : wsl::probability::ccdf(Y.base(), x, wsl::approximate));
    }
    template <class M, bool I, class F, class G, class D>
        requires has_cdf<M> && has_ccdf<M>
    constexpr auto ccdf(monotone_image<M, I, F, G, D> const& Y, typename monotone_image<M, I, F, G, D>::value_type y)
    {
        using V = typename monotone_image<M, I, F, G, D>::value_type;
        auto const x = Y.preimage(y);
        return static_cast<V>(I ? wsl::probability::ccdf(Y.base(), x, wsl::approximate) : wsl::probability::cdf(Y.base(), x, wsl::approximate));
    }
    template <class M, bool I, class F, class G, class D>
        requires has_quantile<M> && has_cquantile<M>
    constexpr auto quantile(monotone_image<M, I, F, G, D> const& Y, double p)
    {
        return Y.image(I ? wsl::probability::quantile(Y.base(), p, wsl::approximate) : wsl::probability::cquantile(Y.base(), p, wsl::approximate));
    }
    template <class M, bool I, class F, class G, class D>
        requires has_quantile<M> && has_cquantile<M>
    constexpr auto cquantile(monotone_image<M, I, F, G, D> const& Y, double q)
    {
        return Y.image(I ? wsl::probability::cquantile(Y.base(), q, wsl::approximate) : wsl::probability::quantile(Y.base(), q, wsl::approximate));
    }
    template <class M, bool I, class F, class G, class D>
        requires has_median<M>
    constexpr auto median(monotone_image<M, I, F, G, D> const& Y) { return Y.image(wsl::probability::median(Y.base(), wsl::approximate)); }

    // ---- Convolution --------------------------------------------------------------------------
    template <class M1, class M2>
    using sum_of = mt::convolution_measure<M1, M2>;
    template <class M1, class M2>
    using moment_of = std::conditional_t<std::is_floating_point_v<typename M1::value_type>, typename M1::value_type, double>;

// Constante de la famille quand l'identité conditionnelle tient.
#define WSL_PROBA_SUM_FAMILY(name)                                                                   \
    if constexpr (sum_of<M1, M2>::has_family)                                                        \
        if constexpr (requires(typename sum_of<M1, M2>::family_type const& F) { wsl::probability::name(F, wsl::approximate); }) \
            if (S.family())                                                                          \
                return static_cast<moment_of<M1, M2>>(wsl::probability::name(*S.family(), wsl::approximate));

    // Cumulants : κ₁ et κ₂ s'ajoutent…
    template <class M1, class M2>
        requires has_mean<M1> && has_mean<M2>
    constexpr moment_of<M1, M2> mean(sum_of<M1, M2> const& S)
    {
        WSL_PROBA_SUM_FAMILY(mean)
        return static_cast<moment_of<M1, M2>>(double(wsl::probability::mean(S.first(), wsl::approximate)) + double(wsl::probability::mean(S.second(), wsl::approximate)));
    }
    template <class M1, class M2>
        requires has_variance<M1> && has_variance<M2>
    constexpr moment_of<M1, M2> variance(sum_of<M1, M2> const& S)
    {
        WSL_PROBA_SUM_FAMILY(variance)
        return static_cast<moment_of<M1, M2>>(double(wsl::probability::variance(S.first(), wsl::approximate)) + double(wsl::probability::variance(S.second(), wsl::approximate)));
    }
    // … ainsi que κ₃ = γ₁ σ³ et κ₄ = γ₂ σ⁴.
    template <class M1, class M2>
        requires has_variance<M1> && has_variance<M2> && has_skewness<M1> && has_skewness<M2>
    constexpr moment_of<M1, M2> skewness(sum_of<M1, M2> const& S)
    {
        namespace fp = rd::sd;
        namespace pm = rd::pm;
        WSL_PROBA_SUM_FAMILY(skewness)
        double const v1 = wsl::probability::variance(S.first(), wsl::approximate), v2 = wsl::probability::variance(S.second(), wsl::approximate), v = v1 + v2;
        double const k3 = fp::unfused_mul(double(wsl::probability::skewness(S.first(), wsl::approximate)), fp::unfused_mul(v1, pm::sqrt(v1)))
                        + fp::unfused_mul(double(wsl::probability::skewness(S.second(), wsl::approximate)), fp::unfused_mul(v2, pm::sqrt(v2)));
        return static_cast<moment_of<M1, M2>>(k3 / (v * pm::sqrt(v)));
    }
    template <class M1, class M2>
        requires has_variance<M1> && has_variance<M2> && has_excess_kurtosis<M1> && has_excess_kurtosis<M2>
    constexpr moment_of<M1, M2> excess_kurtosis(sum_of<M1, M2> const& S)
    {
        namespace fp = rd::sd;
        WSL_PROBA_SUM_FAMILY(excess_kurtosis)
        double const v1 = wsl::probability::variance(S.first(), wsl::approximate), v2 = wsl::probability::variance(S.second(), wsl::approximate), v = v1 + v2;
        double const k4 = fp::unfused_mul(double(wsl::probability::excess_kurtosis(S.first(), wsl::approximate)), fp::unfused_mul(v1, v1))
                        + fp::unfused_mul(double(wsl::probability::excess_kurtosis(S.second(), wsl::approximate)), fp::unfused_mul(v2, v2));
        return static_cast<moment_of<M1, M2>>(k4 / fp::unfused_mul(v, v));
    }
#undef WSL_PROBA_SUM_FAMILY

    // Continue : seulement par une identité conditionnelle.
    template <class M1, class M2>
    concept continuous_family_sum = sum_of<M1, M2>::continuous && sum_of<M1, M2>::has_family;

    template <class M1, class M2>
        requires continuous_family_sum<M1, M2> && has_cdf<typename sum_of<M1, M2>::family_type>
    constexpr auto cdf(sum_of<M1, M2> const& S, typename M1::value_type x)
    {
        using V = typename M1::value_type;
        return S.family() ? static_cast<V>(wsl::probability::cdf(*S.family(), x, wsl::approximate)) : std::numeric_limits<V>::quiet_NaN();
    }
    template <class M1, class M2>
        requires continuous_family_sum<M1, M2> && has_ccdf<typename sum_of<M1, M2>::family_type>
    constexpr auto ccdf(sum_of<M1, M2> const& S, typename M1::value_type x)
    {
        using V = typename M1::value_type;
        return S.family() ? static_cast<V>(wsl::probability::ccdf(*S.family(), x, wsl::approximate)) : std::numeric_limits<V>::quiet_NaN();
    }
    template <class M1, class M2>
        requires continuous_family_sum<M1, M2> && has_quantile<typename sum_of<M1, M2>::family_type>
    constexpr auto quantile(sum_of<M1, M2> const& S, double p)
    {
        if (!S.family())
            throw std::domain_error("wsl::probability::quantile : somme indépendante sans forme connue");
        return static_cast<typename M1::value_type>(wsl::probability::quantile(*S.family(), p, wsl::approximate));
    }
    template <class M1, class M2>
        requires continuous_family_sum<M1, M2> && has_cquantile<typename sum_of<M1, M2>::family_type>
    constexpr auto cquantile(sum_of<M1, M2> const& S, double q)
    {
        if (!S.family())
            throw std::domain_error("wsl::probability::cquantile : somme indépendante sans forme connue");
        return static_cast<typename M1::value_type>(wsl::probability::cquantile(*S.family(), q, wsl::approximate));
    }

    // Discrète : convolution exacte.
    template <class M1, class M2>
    concept discrete_sum = sum_of<M1, M2>::convolvable && has_cdf<M1> && has_cdf<M2> && has_ccdf<M1> && has_ccdf<M2>;

    // Σⱼ P(X = j) f(k − j), termes positifs, en double-double.
    template <class M1, class M2, class F>
    constexpr rd::sd::double_double convolve(sum_of<M1, M2> const& S, typename M1::value_type k, F f)
    {
        using V = typename M1::value_type;
        auto const [lo, hi] = S.range(k);
        rd::sd::double_double s{0.0, 0.0};
        for (V j = lo; j <= hi; ++j)
        {
            s = rd::sum(s, rd::product(double(mt::density(S.first(), j, wsl::approximate)), f(static_cast<V>(k - j))));
            if (j == hi)
                break;
        }
        return s;
    }
    // P(X <= k − sup Y − 1) + Σⱼ P(X = j) P(Y <= k − j)
    template <class M1, class M2>
    constexpr rd::sd::double_double cdf_dd(sum_of<M1, M2> const& S, typename M1::value_type k)
    {
        using V = typename M1::value_type;
        auto s = convolve(S, k, [&](V m) { return double(wsl::probability::cdf(S.second(), m, wsl::approximate)); });
        auto const b = S.second().support().upper;
        if (b < std::numeric_limits<V>::max())                             // j < k − sup Y : P(Y <= k − j) = 1
        {
            V const edge = rd::saturated_difference(rd::saturated_difference(k, b), V(1));
            if (edge >= S.first().support().lower)
                s = rd::sum(s, {double(wsl::probability::cdf(S.first(), edge, wsl::approximate)), 0.0});
        }
        return s;
    }
    // Σⱼ P(X = j) P(Y > k − j) + P(X > k − inf Y)
    template <class M1, class M2>
    constexpr rd::sd::double_double ccdf_dd(sum_of<M1, M2> const& S, typename M1::value_type k)
    {
        using V = typename M1::value_type;
        auto s = convolve(S, k, [&](V m) { return double(wsl::probability::ccdf(S.second(), m, wsl::approximate)); });
        V const edge = rd::saturated_difference(k, S.second().support().lower);   // j > k − inf Y : P(Y > k − j) = 1
        if (edge < S.first().support().upper)
            s = rd::sum(s, {double(wsl::probability::ccdf(S.first(), edge, wsl::approximate)), 0.0});
        return s;
    }
    constexpr double clamp01(double v) noexcept { return v < 0 ? 0.0 : v > 1 ? 1.0 : v; }

    template <class M1, class M2>
        requires discrete_sum<M1, M2>
    constexpr double cdf(sum_of<M1, M2> const& S, typename M1::value_type k)
    {
        if constexpr (sum_of<M1, M2>::has_family)
            if (S.family())
                return wsl::probability::cdf(*S.family(), k, wsl::approximate);
        auto const s = cdf_dd(S, k);
        return clamp01(s.hi + s.lo);
    }
    template <class M1, class M2>
        requires discrete_sum<M1, M2>
    constexpr double ccdf(sum_of<M1, M2> const& S, typename M1::value_type k)
    {
        if constexpr (sum_of<M1, M2>::has_family)
            if (S.family())
                return wsl::probability::ccdf(*S.family(), k, wsl::approximate);
        auto const s = ccdf_dd(S, k);
        return clamp01(s.hi + s.lo);
    }
    // Plus petit k tel que P(X + Y <= k) >= p.
    template <class M1, class M2>
        requires discrete_sum<M1, M2>
    constexpr typename M1::value_type quantile(sum_of<M1, M2> const& S, double p)
    {
        using V = typename M1::value_type;
        if (!(p >= 0 && p <= 1))
            throw std::domain_error("wsl::probability::quantile : p doit être dans [0, 1]");
        if constexpr (sum_of<M1, M2>::has_family && has_quantile<typename sum_of<M1, M2>::family_type>)
            if (S.family())
                return wsl::probability::quantile(*S.family(), p, wsl::approximate);
        auto const [low, high] = S.support();
        if (p == 0)
            return low;
        if (p == 1)
            return high;
        V guess = low;
        if constexpr (has_quantile<M1> && has_quantile<M2>)
            guess = rd::saturated_sum(wsl::probability::quantile(S.first(), p, wsl::approximate), wsl::probability::quantile(S.second(), p, wsl::approximate));
        double const q = 1.0 - p;                                          // utilisé pour p > ½ : exact
        auto const ge = [&](V k) { return p <= 0.5 ? rd::at_least(cdf_dd(S, k), p) : rd::at_most(ccdf_dd(S, k), q); };
        return rd::smallest_true(guess, low, high, ge);
    }
}

namespace wsl::inline WSL_DEFAULTS::probability
{
    // Extension du domaine des probabilités (décision 56) : les membres d'une loi, pour une
    // construction de measure_theory dont toutes les composantes sont des lois.
    template <class Self>
    struct domain::extension
    {
        static constexpr exactness sampling = detail::rules::sampling_of<Self>::value;

        friend constexpr domain measure_domain(Self const&) noexcept { return {}; }

        // Tirage natif (exact pour une construction exacte) et approché.
        template <class S, std::uniform_random_bit_generator G>
        constexpr auto sample(this S const& s, G& g)
        {
            return draw(s, g, detail::rules::native_t{});
        }
        template <class S, std::uniform_random_bit_generator G>
        constexpr auto sample(this S const& s, G& g, approximate_t)
        {
            return draw(s, g, detail::rules::approximate_t_{});
        }
        // X(g, étiquettes…), X(n, g, étiquettes…) : comme les lois (law_interface).
        template <class S, std::uniform_random_bit_generator G, class... M>
            requires mode_set<M...>
        constexpr auto operator()(this S const& s, G& g, M... m)
        {
            return wsl::probability::sample(s, g, m...);
        }
        template <class S, std::uniform_random_bit_generator G, class... M>
            requires mode_set<M...>
        constexpr auto operator()(this S const& s, std::size_t n, G& g, M... m)
        {
            std::vector<std::remove_cvref_t<decltype(wsl::probability::sample(s, g, m...))>> out;
            out.reserve(n);
            for (std::size_t i = 0; i < n; ++i)
                out.push_back(wsl::probability::sample(s, g, m...));
            return out;
        }

        // pdf, pmf : la densité, selon la référence ; étiquettes transmises.
        template <class S, class... Mode>
            requires detail::rules::lebesgue_like<measure_theory::reference_measure_t<S>> && measure_theory::has_density<S>
                     && requires(S const& s, typename S::value_type const& x) { measure_theory::density(s, x, Mode{}...); }
        constexpr auto pdf(this S const& s, typename S::value_type const& x, Mode... m) { return measure_theory::density(s, x, m...); }
        template <class S, class... Mode>
            requires detail::rules::lebesgue_like<measure_theory::reference_measure_t<S>> && measure_theory::has_log_density<S>
                     && requires(S const& s, typename S::value_type const& x) { measure_theory::log_density(s, x, Mode{}...); }
        constexpr auto log_pdf(this S const& s, typename S::value_type const& x, Mode... m) { return measure_theory::log_density(s, x, m...); }
        template <class S, class... Mode>
            requires detail::rules::counting_like<measure_theory::reference_measure_t<S>> && measure_theory::has_density<S>
                     && requires(S const& s, typename S::value_type const& x) { measure_theory::density(s, x, Mode{}...); }
        constexpr auto pmf(this S const& s, typename S::value_type const& x, Mode... m) { return measure_theory::density(s, x, m...); }
        template <class S, class... Mode>
            requires detail::rules::counting_like<measure_theory::reference_measure_t<S>> && measure_theory::has_log_density<S>
                     && requires(S const& s, typename S::value_type const& x) { measure_theory::log_density(s, x, Mode{}...); }
        constexpr auto log_pmf(this S const& s, typename S::value_type const& x, Mode... m) { return measure_theory::log_density(s, x, m...); }

// Une opération de la loi : la règle de la feuille (leaf<S>, qui reçoit les étiquettes et dit
// ce qu'elle a d'exact), la règle structurelle de la construction (qui reçoit les étiquettes :
// recopie de résultats exacts), ou sa règle calculée (approchée : l'arrondi correct ne se compose
// pas, décision 57).
#define WSL_PROBA_RULE_POINT(name, argument)                                                         \
        template <class S, class... Mode>                                                            \
            requires mode_set<Mode...>                                                               \
                     && (requires(S const& s, argument v) { detail::rules::leaf<S>::name(s, v, Mode{}...); } \
                         || (approximate_allowed<Mode...> && requires(S const& s, argument v) { detail::rules::name(s, v); })) \
        constexpr auto name(this S const& s, argument v, Mode... m)                                  \
        {                                                                                            \
            if constexpr (requires { detail::rules::leaf<S>::name(s, v, m...); })                    \
                return detail::rules::leaf<S>::name(s, v, m...);                                     \
            else                                                                                     \
                return detail::rules::name(s, v);                                                    \
        }
#define WSL_PROBA_RULE_CONSTANT(name)                                                                \
        template <class S, class... Mode>                                                            \
            requires mode_set<Mode...>                                                               \
                     && (requires(S const& s) { detail::rules::leaf<S>::name(s, Mode{}...); }        \
                         || requires(S const& s) { detail::rules::name(s, Mode{}...); }              \
                         || (approximate_allowed<Mode...> && requires(S const& s) { detail::rules::name(s); })) \
        constexpr auto name(this S const& s, Mode... m)                                              \
        {                                                                                            \
            if constexpr (requires { detail::rules::leaf<S>::name(s, m...); })                       \
                return detail::rules::leaf<S>::name(s, m...);                                        \
            else if constexpr (requires { detail::rules::name(s, m...); })                           \
                return detail::rules::name(s, m...);                                                 \
            else                                                                                     \
                return detail::rules::name(s);                                                       \
        }
        WSL_PROBA_RULE_POINT(cdf, typename S::value_type const&)
        WSL_PROBA_RULE_POINT(ccdf, typename S::value_type const&)
        WSL_PROBA_RULE_POINT(quantile, double)
        WSL_PROBA_RULE_POINT(cquantile, double)
        WSL_PROBA_RULE_CONSTANT(mean)
        WSL_PROBA_RULE_CONSTANT(variance)
        WSL_PROBA_RULE_CONSTANT(skewness)
        WSL_PROBA_RULE_CONSTANT(excess_kurtosis)
        WSL_PROBA_RULE_CONSTANT(entropy)
        WSL_PROBA_RULE_CONSTANT(median)
        WSL_PROBA_RULE_CONSTANT(mode)
#undef WSL_PROBA_RULE_POINT
#undef WSL_PROBA_RULE_CONSTANT

        friend constexpr bool operator==(extension const&, extension const&) noexcept = default;

        // Support : pour une feuille (une construction a celui de measure_theory).
        template <class S, class... Mode>
            requires mode_set<Mode...> && requires(S const& s) { detail::rules::leaf<S>::support(s, Mode{}...); }
        constexpr auto support(this S const& s, Mode... m)
        {
            return detail::rules::leaf<S>::support(s, m...);
        }

    private:
        template <class S, class G, class D>
        static constexpr auto draw(S const& s, G& g, D d)
        {
            if constexpr (requires { detail::rules::leaf<S>::draw(s, g, d); })
                return detail::rules::leaf<S>::draw(s, g, d);
            else
                return detail::rules::draw(s, g, d);
        }
    };
}
