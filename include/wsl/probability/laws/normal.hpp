#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>
#include <wsl/probability/detail/exact.hpp>

// Loi normale (gaussienne) de moyenne μ et d'écart type σ > 0 :
// densité e^{−z²/2} / (σ √(2π)), z = (x − μ)/σ.
//
//   wsl::probability::laws::normal X({.mean = 0, .stddev = 1});
//   X.variance(); X.pdf(1.0); X.cdf(-3.0); X.quantile(0.975);
//
// Tirage exact : |Z| tirée exactement (rejet exponentiel décidé en arithmétique
// d'intervalles sur des réels paresseux, voir detail/lazy.hpp), signe uniforme,
// puis l'arrondi correct de μ + σ Z. Tirage rapide () : ziggourat.
//
// Densité, répartition, survie, quantile : z en double-double, erfc et son
// développement au premier ordre pour l'argument double-double, un seul arrondi
// final ; quantile par erfc_inv puis un pas de Newton en double-double. Erreurs
// mesurées dans tests/test_random_precision.cpp.

#include <wsl/probability/laws/basic.hpp>
#include <wsl/random/detail/arithmetic.hpp>
#include <wsl/probability/detail/gaussian.hpp>
#include <wsl/random/detail/lazy.hpp>
#include <wsl/random/detail/lazy_root.hpp>
#include <wsl/random/detail/ziggurat_tables.hpp>
#include <wsl/probability/law.hpp>
#include <wsl/random/uniform.hpp>
#include <wsl/random/detail/float_math.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>

namespace wsl::probability::laws
{
}

// Outils internes : dans wsl::probability::detail (un seul « detail » visible depuis probability).
namespace wsl::probability::detail
{
        // Ziggourat de Marsaglia et Tsang (2000), 256 couches : un mot de 64 bits
        // donne la couche (8 bits), le signe (1 bit) et l'abscisse (53 bits) ; la
        // queue au-delà de R par la méthode de Marsaglia (1964). Z normale centrée
        // réduite, approchée (abscisses sur 53 bits), bit-exacte.
        template <class G>
        constexpr double ziggurat_normal(G& g)
        {
            for (;;)
            {
                std::uint64_t const b = random::random_bits(g);
                auto const i = static_cast<std::size_t>(b & 0xff);
                bool const negative = ((b >> 8) & 1) != 0;
                double const x = sd::unfused_mul(static_cast<double>(b >> 11) * 0x1p-53, ziggurat_x[i]);
                if (x < ziggurat_x[i + 1])                                  // dans le rectangle : 99 % des cas
                    return negative ? -x : x;
                if (i == 0)                                                 // queue : R + a, a = −log(U₁)/R,
                {                                                           // si −2 log(U₂) > a²
                    double a = 0, t = 0;
                    do
                    {
                        a = sd::unfused_mul(-wsl::random::detail::pm::log(uniform_positive(g)), ziggurat_inv_r);
                        t = -wsl::random::detail::pm::log(uniform_positive(g));
                    } while (t + t < sd::unfused_mul(a, a));
                    double const y = ziggurat_r + a;
                    return negative ? -y : y;
                }
                double const y = ziggurat_f[i] + sd::unfused_mul(random::uniform_real<double>(g, wsl::exact), ziggurat_f[i + 1] - ziggurat_f[i]);
                if (y < wsl::random::detail::pm::exp(sd::unfused_mul(sd::unfused_mul(x, x), -0.5)))  // dans le coin, sous la courbe
                    return negative ? -x : x;
            }
        }
}

namespace wsl::probability::laws
{

    template <law_number RealType = double>
    class normal : public law_interface
    {
        using T = RealType;

    public:
        using value_type = T;
        static constexpr exactness sampling = exactness::exact;

        // Écart type .stddev ou variance .variance (l'un des deux au plus ; aucun : σ = 1), exacts
        // tous deux : la forme canonique est la variance exacte (σ² en double-double pour .stddev).
        struct parameters
        {
            T mean = 0;
            std::optional<T> stddev = std::nullopt, variance = std::nullopt;
        };
        using param_type = parameters;
        constexpr param_type param() const
        {
            if (sd_ != 0)
                return {.mean = mean_, .stddev = sd_, .variance = std::nullopt};
            return {.mean = mean_, .stddev = std::nullopt, .variance = static_cast<T>(detail::rounded(var_))};
        }

        constexpr normal() : normal(parameters{}) {}

        constexpr normal(parameters p) : mean_(p.mean)
        {
            if ((p.stddev && p.variance) || !detail::is_finite(mean_))
                throw std::domain_error("wsl::probability::laws::normal : il faut mean fini, et .stddev ou .variance (pas les deux), > 0 et finis");
            if (p.variance)
            {
                double const v = *p.variance;
                if (!(v > 0) || !detail::is_finite(v))
                    throw std::domain_error("wsl::probability::laws::normal : il faut variance > 0, finie");
                set_variance(detail::normalized(v, 0.0));
                return;
            }
            T const sigma = p.stddev ? *p.stddev : T(1);
            if (!(sigma > 0) || !detail::is_finite(sigma))
                throw std::domain_error("wsl::probability::laws::normal : il faut stddev > 0, fini");
            sd_ = sigma;
            var_ = detail::normalized(double(sigma), 0.0) * detail::normalized(double(sigma), 0.0);   // exact
        }

        // Forme canonique : variance exacte v > 0 à l'échelle (identités de l'algèbre).
        constexpr normal(T mean, detail::scaled const& variance) : mean_(mean)
        {
            if (!detail::is_finite(mean_) || !(variance.hi > 0) || variance.e > 2047)
                throw std::domain_error("wsl::probability::laws::normal : il faut mean fini et variance > 0, finie");
            set_variance(variance);
        }

        // σ arrondi (exact s'il est un T), variance exacte.
        constexpr T stddev() const noexcept { return sd_ != 0 ? sd_ : static_cast<T>(detail::rounded(sigma_)); }
        constexpr detail::scaled const& exact_variance() const noexcept { return var_; }
        constexpr bool has_double_stddev() const noexcept { return sd_ != 0; }   // σ = √v est un T
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr sets::interval<T> support(Mode...) const noexcept
        {
            return {-std::numeric_limits<T>::infinity(), std::numeric_limits<T>::infinity()};
        }

        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T mean(Mode...) const noexcept { return mean_; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T median(Mode...) const noexcept { return mean_; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T mode(Mode...) const noexcept { return mean_; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T variance(Mode...) const noexcept { if constexpr (detail::exact_requested_v<Mode...>) return detail::rational(var_).template rounded<T>(); return static_cast<T>(detail::rounded(var_)); }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T skewness(Mode...) const noexcept { return 0; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T excess_kurtosis(Mode...) const noexcept { return 0; }
        // log σ + (1 + log 2π)/2.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T entropy(Mode...) const noexcept
        {
            namespace fp = detail::sd;
            auto const [hi, lo] = log_sigma();
            auto const [s, s_error] = fp::two_sum(hi, detail::normal_entropy_hi);
            return static_cast<T>(s + (s_error + (lo + detail::normal_entropy_lo)));
        }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T pdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            namespace fp = detail::sd;
            auto const [z_hi, z_lo] = X.with_sigma([&](auto const& s) { return detail::standardize(x, X.mean_, s); });
            double const a = detail::magnitude(z_hi);
            if (!(a < 54.6))                                                // e^{−z²/2}/(σ√2π) < 2^-1075 ; NaN
                return a == a ? T(0) : T(z_hi);
            detail::scaled e{1.0, 0.0, 0};
            if (a >= 0x1p-480)                                              // sinon e^{−z²/2} s'arrondit à 1
            {
                auto const [s, s_error] = fp::two_product(z_hi, z_hi);
                double const s_lo = s_error + fp::unfused_mul(2.0, fp::unfused_mul(z_hi, z_lo));
                e = detail::exp_scaled(fp::unfused_mul(s, -0.5), fp::unfused_mul(s_lo, -0.5));
            }
            detail::scaled const c = detail::normalized(detail::inv_sqrt_2pi_hi, detail::inv_sqrt_2pi_lo);
            return static_cast<T>(detail::rounded(X.with_sigma([&](auto const& s) { return e * c / s; })));
        }

        // −z²/2 − log σ − log(2π)/2.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T log_pdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            namespace fp = detail::sd;
            auto const [z_hi, z_lo] = X.with_sigma([&](auto const& s) { return detail::standardize(x, X.mean_, s); });
            double const a = detail::magnitude(z_hi);
            if (!(a < 0x1p500))                                             // z²/2 domine (−∞ compris) ; NaN
                return static_cast<T>(-fp::unfused_mul(fp::unfused_mul(z_hi, z_hi), 0.5));
            double y_hi = 0, y_lo = 0;
            if (a >= 0x1p-480)
            {
                auto const [s, s_error] = fp::two_product(z_hi, z_hi);
                y_hi = fp::unfused_mul(s, 0.5);
                y_lo = fp::unfused_mul(s_error + fp::unfused_mul(2.0, fp::unfused_mul(z_hi, z_lo)), 0.5);
            }
            auto const [l_hi, l_lo] = X.log_sigma();
            auto const [s1, e1] = fp::two_sum(-y_hi, -l_hi);
            auto const [s2, e2] = fp::two_sum(s1, -detail::half_log_2pi_hi);
            return static_cast<T>(s2 + ((e1 + e2) - ((y_lo + l_lo) + detail::half_log_2pi_lo)));
        }

        // Φ(z) = erfc(−z/√2)/2.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T cdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            auto const [w_hi, w_lo] = X.scaled_argument(x);
            return static_cast<T>(detail::half_erfc(-w_hi, -w_lo));
        }

        // 1 − Φ(z) = erfc(z/√2)/2, sans annulation.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T ccdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            auto const [w_hi, w_lo] = X.scaled_argument(x);
            return static_cast<T>(detail::half_erfc(w_hi, w_lo));
        }

        // μ + σ Φ^{-1}(p).
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T quantile(double p, Mode...) const
        {
            auto const& X = *this;
            if (!(p >= 0 && p <= 1))
                throw std::domain_error("wsl::probability::quantile : p doit être dans [0, 1]");
            if (p == 0)
                return -std::numeric_limits<T>::infinity();
            if (p == 1)
                return std::numeric_limits<T>::infinity();
            auto const [x_hi, x_lo] = detail::standard_quantile(p);
            if (x_hi == 0)
                return X.mean_;
            return static_cast<T>(X.with_sigma([&](auto const& s) { return detail::affine(X.mean_, s, x_hi, x_lo); }));
        }

        // Quantile de survie : x tel que P(X > x) = q (q exact, sans passer par 1 − q).
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T cquantile(double q, Mode...) const
        {
            auto const& X = *this;
            if (!(q >= 0 && q <= 1))
                throw std::domain_error("wsl::probability::cquantile : q doit être dans [0, 1]");
            if (q >= 0.5)
                return wsl::probability::quantile(X, 1.0 - q);                                // 1 − q exact
            if (q == 0)
                return std::numeric_limits<T>::infinity();
            auto const [x_hi, x_lo] = detail::standard_quantile(q);         // μ − σ Φ⁻¹(q)
            return static_cast<T>(X.with_sigma([&](auto const& s) { return detail::affine(X.mean_, s, -x_hi, -x_lo); }));
        }

        template <std::uniform_random_bit_generator G>
        constexpr T sample(G& g) const
        {
            auto const& X = *this;
            detail::lazy_real v = detail::exact_half_normal(g);
            bool const negative = (random::random_bits(g) >> 63) != 0;
            if (X.sd_ != 0)
                return detail::round_lazy<T>(X.mean_, X.sd_, 1.0, negative, v, g);
            return detail::round_lazy_root<T>(X.mean_, X.var_, double(X.stddev()), negative, v, g);   // √v exact
        }

        // Ziggourat (approché, bit-exact) : μ + σ Z, deux arrondis (σ arrondi s'il n'est pas un double).
        template <std::uniform_random_bit_generator G>
        constexpr T sample(G& g, wsl::detail::approximate_t) const
        {
            auto const& X = *this;
            return static_cast<T>(double(X.mean_) + detail::sd::unfused_mul(double(X.stddev()), detail::ziggurat_normal(g)));
        }

        // Égalité en loi : même moyenne, même variance exacte.
        // Identités de l'algèbre (décision 56) : a N(μ, σ) + b = N(aμ + b, |a|σ) (variance a²v en
        // double-double, un arrondi à 2^-106 au plus ; moyenne arrondie une fois) ;
        // N(μ₁, σ₁) ∗ N(μ₂, σ₂) = N(μ₁ + μ₂, √(σ₁² + σ₂²)) (variances additionnées en double-double).
        constexpr normal pushforward(measure_theory::affine_map f) const
        {
            detail::scaled const a2 = detail::normalized(detail::magnitude(f.scale), 0.0) * detail::normalized(detail::magnitude(f.scale), 0.0);
            return normal(static_cast<T>(detail::linear(f.scale, double(mean()), f.shift)), a2 * exact_variance());
        }
        friend constexpr normal convolution(normal const& X, normal const& Y)
        {
            return normal(static_cast<T>(double(X.mean()) + double(Y.mean())), detail::add_scaled(X.exact_variance(), Y.exact_variance()));
        }

        friend constexpr bool operator==(normal const& a, normal const& b) noexcept
        {
            return a.mean_ == b.mean_ && a.var_.hi == b.var_.hi && a.var_.lo == b.var_.lo && a.var_.e == b.var_.e;
        }

    private:
        // σ double (voie rapide, calculs inchangés) si √v en est un, sinon σ = √v à l'échelle.
        constexpr void set_variance(detail::scaled const& v)
        {
            var_ = v;
            detail::scaled const root = detail::sqrt(v);
            double const s = detail::rounded(root);                         // candidat (v peut déborder du double)
            bool exact = s > 0 && detail::is_finite(s) && double(static_cast<T>(s)) == s;
            if (exact)
            {
                detail::scaled const square = detail::normalized(s, 0.0) * detail::normalized(s, 0.0);
                exact = square.hi == v.hi && square.lo == v.lo && square.e == v.e;
            }
            if (exact)
                sd_ = static_cast<T>(s);
            else
            {
                sd_ = 0;
                sigma_ = root;
            }
        }
        template <class F>
        constexpr auto with_sigma(F const& f) const noexcept
        {
            if (sd_ != 0)
                return f(double(sd_));
            return f(sigma_);
        }
        constexpr detail::sd::double_double log_sigma() const noexcept     // log σ = ½ log v
        {
            if (sd_ != 0)
                return detail::log_precise(double(sd_));
            auto const [hi, lo] = detail::log(var_);
            return {detail::sd::unfused_mul(hi, 0.5), detail::sd::unfused_mul(lo, 0.5)};
        }

        // z/√2 en double-double.
        constexpr detail::sd::double_double scaled_argument(T x) const noexcept
        {
            namespace fp = detail::sd;
            auto const [z_hi, z_lo] = with_sigma([&](auto const& s) { return detail::standardize(x, mean_, s); });
            if (z_hi == 0 || !detail::is_finite(z_hi))
                return {z_hi, 0.0};
            auto const [m, m_error] = fp::two_product(z_hi, detail::inv_sqrt2_hi);
            auto const [hi, lo] = fp::fast_two_sum(m, m_error + (fp::unfused_mul(z_hi, detail::inv_sqrt2_lo) + fp::unfused_mul(z_lo, detail::inv_sqrt2_hi)));
            return {hi, lo};
        }

        T mean_;
        T sd_ = 0;                                                          // σ s'il est un T (sinon 0)
        detail::scaled var_{1.0, 0.0, 0};                                   // variance exacte
        detail::scaled sigma_{1.0, 0.0, 0};                                 // √v, si sd_ == 0
    };

    // Normale sur les nombres rigoureux (#109) : moyenne et variance dans P, densité, répartition
    // (erfc) et quantile (erf⁻¹) réels, en précision arbitraire.
    template <detail::rigorous::rigorous_real P>
    class normal<P> : public law_interface
    {
        using R = detail::rigorous::real_t<P>;

    public:
        using real_type = P;
        using value_type = R;
        static constexpr exactness sampling = exactness::exact;

        // Écart type .stddev ou variance .variance (l'un des deux au plus ; aucun : σ = 1).
        struct parameters
        {
            P mean = 0;
            std::optional<P> stddev = std::nullopt, variance = std::nullopt;
        };
        using param_type = parameters;
        param_type param() const { return {.mean = mean_, .stddev = sd_, .variance = var_}; }

        normal() : normal(parameters{}) {}
        normal(parameters q) : mean_(q.mean), sd_(q.stddev), var_(q.variance)
        {
            if (q.stddev && q.variance)
                throw std::domain_error("wsl::probability::laws::normal : .stddev ou .variance, pas les deux");
            if (!sd_ && !var_)
                sd_ = P(1);
            if (sd_ ? !detail::rigorous::decided(P(0) < *sd_) : !detail::rigorous::decided(P(0) < *var_))
                throw std::domain_error("wsl::probability::laws::normal : écart type ou variance > 0");
        }

        P mean() const { return mean_; }
        P median() const { return mean_; }
        P mode() const { return mean_; }
        P skewness() const { return P(0); }
        P excess_kurtosis() const { return P(0); }
        P variance() const { return sd_ ? *sd_ * *sd_ : *var_; }
        R stddev() const { return sd_ ? R(*sd_) : sqrt(R(*var_)); }
        sets::interval<R> support() const { return sets::interval<R>::entire(); }
        // ½ ln(2πe σ²).
        R entropy() const { return log(R(2) * R::pi() * exp(R(1)) * R(variance())) / 2; }

        template <detail::rigorous::exact_argument X>
        R pdf(X const& x) const
        {
            R const z = (R(x) - R(mean_)) / stddev();
            return exp(-z * z / 2) / (stddev() * sqrt(2 * R::pi()));
        }
        template <detail::rigorous::exact_argument X>
        R log_pdf(X const& x) const
        {
            R const z = (R(x) - R(mean_)) / stddev();
            return -z * z / 2 - log(stddev()) - log(2 * R::pi()) / 2;
        }
        template <detail::rigorous::exact_argument X>
        R cdf(X const& x) const
        {
            return erfc(-(R(x) - R(mean_)) / (stddev() * sqrt(R(2)))) / 2;
        }
        template <detail::rigorous::exact_argument X>
        R ccdf(X const& x) const
        {
            return erfc((R(x) - R(mean_)) / (stddev() * sqrt(R(2)))) / 2;
        }
        // μ + σ √2 erf⁻¹(2p − 1), p ∈ (0, 1).
        template <detail::rigorous::exact_argument X>
        R quantile(X const& p) const
        {
            detail::rigorous::check_open_probability(R(p), "normal");
            return R(mean_) + stddev() * sqrt(R(2)) * erf_inv(2 * R(p) - 1);
        }
        template <detail::rigorous::exact_argument X>
        R cquantile(X const& q) const
        {
            detail::rigorous::check_open_probability(R(q), "normal");
            return R(mean_) - stddev() * sqrt(R(2)) * erf_inv(2 * R(q) - 1);
        }
        template <class G>
        R sample(G& g) const
        {
            auto const v = random::detail::exact_half_normal(g);
            bool const negative = (random::random_bits(g) >> 63) != 0;
            R const z = detail::rigorous::lazy_of(v, g);
            return R(mean_) + stddev() * (negative ? -z : z);
        }

        friend bool operator==(normal const& a, normal const& b)
        {
            return detail::rigorous::decided(a.mean_ == b.mean_) && detail::rigorous::decided(a.variance() == b.variance());
        }

    private:
        P mean_;
        std::optional<P> sd_, var_;
    };
}
