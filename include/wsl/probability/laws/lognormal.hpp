#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>

// Loi log-normale : X = e^Y, Y normale de moyenne μ et d'écart type σ > 0 (paramètres
// de log X) ; densité φ((log x − μ)/σ)/(σx) sur (0, +∞).
//
//   wsl::probability::laws::lognormal X({.log_mean = 0, .log_stddev = 0.5});
//   X.median(); X.cdf(2.0); X.quantile(0.9); X(g);
//
// Les fonctions de la loi passent par celles de la normale : z = (log x − μ)/σ avec
// log x en double-double, erfc corrigée au premier ordre pour la répartition ;
// quantile exp(μ + σΦ⁻¹(p)), l'exposant en double-double, un seul arrondi. Moments
// e^{μ + σ²/2}, (e^{σ²} − 1) e^{2μ + σ²}… de même.
//
// Tirage (approché, bit-exact) : e^Y, Y tirée exactement (wsl::probability::laws::normal) ; wsl::approximate :
// Y par la ziggourat.

#include <wsl/probability/laws/basic.hpp>
#include <wsl/random/detail/arithmetic.hpp>
#include <wsl/probability/law.hpp>
#include <wsl/probability/laws/normal.hpp>
#include <wsl/random/detail/float_math.hpp>

#include <limits>
#include <optional>
#include <random>
#include <stdexcept>

namespace wsl::inline WSL_DEFAULTS::probability::laws
{
    template <law_real T = double>
    class lognormal : public law_interface
    {
    public:
        using value_type = T;
        static constexpr exactness sampling = exactness::approximate;

        struct parameters
        {
            T log_mean, log_stddev;
        };
        using param_type = parameters;
        constexpr param_type param() const { return {.log_mean = log_mean(), .log_stddev = log_stddev()}; }

        constexpr lognormal(parameters p) : mu_(p.log_mean), sigma_(p.log_stddev)
        {
            if (!detail::is_finite(mu_) || !(sigma_ > 0) || !detail::is_finite(sigma_))
                throw std::domain_error("wsl::probability::laws::lognormal : il faut log_mean fini et log_stddev > 0, fini");
        }

        constexpr T log_mean() const noexcept { return mu_; }
        constexpr T log_stddev() const noexcept { return sigma_; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr interval<T> support(Mode...) const noexcept { return {T(0), std::numeric_limits<T>::infinity()}; }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T median(Mode...) const noexcept { return exponential_of(mu_, 0.0); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T mean(Mode...) const noexcept { return exponential_of(mu_, 0.5); }       // e^{μ + σ²/2}
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T mode(Mode...) const noexcept { return exponential_of(mu_, -1.0); }      // e^{μ − σ²}
        // (e^{σ²} − 1) e^{2μ + σ²}
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T variance(Mode...) const noexcept
        {
            namespace fp = detail::sd;
            auto const [s_hi, s_lo] = fp::two_product(double(sigma_), double(sigma_));
            fp::double_double m1{};
            if (s_hi <= 1)
                m1 = detail::expm1_double_double(s_hi, s_lo);
            else
            {
                auto const [e_hi, e_lo] = detail::unscaled(detail::exp_scaled(s_hi > 1400 ? 1400 : s_hi, s_lo));
                m1 = detail::sum({e_hi, e_lo}, {-1.0, 0.0});
            }
            auto const [t_hi, t_lo] = detail::sum({fp::unfused_mul(double(mu_), 2.0), 0.0}, {s_hi, s_lo});
            if (t_hi > 1400 || s_hi > 1400)
                return std::numeric_limits<T>::infinity();
            return static_cast<T>(detail::rounded(detail::normalized(m1.hi, m1.lo) * detail::exp_scaled(t_hi, t_lo)));
        }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T skewness(Mode...) const noexcept
        {
            double const e = wsl::random::detail::pm::exp(detail::sd::unfused_mul(double(sigma_), double(sigma_)));
            return static_cast<T>(detail::sd::unfused_mul(e + 2, wsl::random::detail::pm::sqrt(e - 1)));
        }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T excess_kurtosis(Mode...) const noexcept
        {
            namespace fp = detail::sd;
            double const e = wsl::random::detail::pm::exp(fp::unfused_mul(double(sigma_), double(sigma_)));
            double const e2 = fp::unfused_mul(e, e);
            return static_cast<T>(((fp::unfused_mul(e2, e2) + fp::unfused_mul(2.0, fp::unfused_mul(e2, e))) + fp::unfused_mul(3.0, e2)) - 6.0);
        }
        // μ + log σ + (1 + log 2π)/2
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T entropy(Mode...) const noexcept
        {
            auto const [hi, lo] = detail::log_precise(double(sigma_));
            auto e = detail::sum({double(mu_), 0.0}, {hi, lo});
            e = detail::sum(e, {detail::normal_entropy_hi, detail::normal_entropy_lo});
            return static_cast<T>(e.hi + e.lo);
        }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T pdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            namespace fp = detail::sd;
            double const v = x;
            if (!(v > 0))
                return v == v ? T(0) : x;
            if (v == std::numeric_limits<double>::infinity())
                return 0;
            auto const [z_hi, z_lo] = X.standard(v);
            if (!(detail::magnitude(z_hi) < 54.6))
                return 0;
            detail::scaled e{1.0, 0.0, 0};
            if (detail::magnitude(z_hi) >= 0x1p-480)
            {
                auto const [s, s_error] = fp::two_product(z_hi, z_hi);
                double const s_lo = s_error + fp::unfused_mul(2.0, fp::unfused_mul(z_hi, z_lo));
                e = detail::exp_scaled(fp::unfused_mul(s, -0.5), fp::unfused_mul(s_lo, -0.5));
            }
            detail::scaled const c = detail::normalized(detail::inv_sqrt_2pi_hi, detail::inv_sqrt_2pi_lo);
            return static_cast<T>(detail::rounded(e * c / double(X.sigma_) / v));
        }

        // −z²/2 − log σ − log x − log(2π)/2
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T log_pdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            namespace fp = detail::sd;
            double const v = x;
            if (!(v > 0))
                return v == v ? -std::numeric_limits<T>::infinity() : x;
            if (v == std::numeric_limits<double>::infinity())
                return -std::numeric_limits<T>::infinity();
            auto const [z_hi, z_lo] = X.standard(v);
            auto const [s, s_error] = fp::two_product(z_hi, z_hi);
            fp::double_double e{fp::unfused_mul(s, -0.5), fp::unfused_mul(s_error + fp::unfused_mul(2.0, fp::unfused_mul(z_hi, z_lo)), -0.5)};
            auto const ls = detail::log_precise(double(X.sigma_)), lx = detail::log_precise(v);
            e = detail::sum(e, {-ls.hi, -ls.lo});
            e = detail::sum(e, {-lx.hi, -lx.lo});
            e = detail::sum(e, {-detail::half_log_2pi_hi, -detail::half_log_2pi_lo});
            return static_cast<T>(e.hi + e.lo);
        }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T cdf(T x, Mode...) const noexcept { auto const& X = *this; return X.distribution(x, false); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T ccdf(T x, Mode...) const noexcept { auto const& X = *this; return X.distribution(x, true); }

        // e^{μ + σ Φ⁻¹(p)}
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T quantile(double p, Mode...) const
        {
            auto const& X = *this;
            if (!(p >= 0 && p <= 1))
                throw std::domain_error("wsl::probability::quantile : p doit être dans [0, 1]");
            if (p == 0)
                return 0;
            if (p == 1)
                return std::numeric_limits<T>::infinity();
            auto const [x_hi, x_lo] = detail::standard_quantile(p);
            auto const y = detail::sum({double(X.mu_), 0.0}, detail::mul({double(X.sigma_), 0.0}, {x_hi, x_lo}));
            if (y.hi > 1400)
                return std::numeric_limits<T>::infinity();
            if (y.hi < -1500)
                return 0;
            return static_cast<T>(detail::rounded(detail::exp_scaled(y.hi, y.lo)));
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
                return wsl::probability::quantile(X, 1.0 - q, wsl::approximate);                                // 1 − q exact
            if (q == 0)
                return std::numeric_limits<T>::infinity();
            auto const [x_hi, x_lo] = detail::standard_quantile(q);         // e^{μ − σ Φ⁻¹(q)}
            auto const y = detail::sum({double(X.mu_), 0.0}, detail::mul({double(X.sigma_), 0.0}, {-x_hi, -x_lo}));
            if (y.hi > 1400)
                return std::numeric_limits<T>::infinity();
            if (y.hi < -1500)
                return 0;
            return static_cast<T>(detail::rounded(detail::exp_scaled(y.hi, y.lo)));
        }

        template <std::uniform_random_bit_generator G>
        constexpr T sample(G& g) const
        {
            auto const& X = *this;
            return static_cast<T>(wsl::random::detail::pm::exp(double(detail::native_sample(normal<double>({.mean = X.mu_, .stddev = X.sigma_}), g))));
        }
        template <std::uniform_random_bit_generator G>
        constexpr T sample(G& g, approximate_t) const
        {
            auto const& X = *this;
            return static_cast<T>(wsl::random::detail::pm::exp(double(X.mu_) + detail::sd::unfused_mul(double(X.sigma_), detail::ziggurat_normal(g))));
        }

        // Identité de l'algèbre (décision 56) : c e^Y = e^{Y + log c} (c > 0, sans translation),
        // μ + log c arrondi une fois ; vide sinon.
        constexpr std::optional<lognormal> pushforward(measure_theory::affine_map f) const noexcept
        {
            if (!(f.shift == 0 && f.scale > 0))
                return std::nullopt;
            auto const m = detail::sum({double(log_mean()), 0.0}, detail::log_precise(f.scale));
            auto const mu = static_cast<T>(m.hi + m.lo);
            if (!detail::is_finite(mu))
                return std::nullopt;
            return lognormal({.log_mean = mu, .log_stddev = log_stddev()});
        }

        friend constexpr bool operator==(lognormal const&, lognormal const&) = default;

    private:
        // e^{μ + c σ²}, c dans {0, ½, −1}, l'exposant en double-double.
        constexpr T exponential_of(double mu, double c) const noexcept
        {
            namespace fp = detail::sd;
            auto const [s_hi, s_lo] = fp::two_product(double(sigma_), double(sigma_));
            auto const y = detail::sum({mu, 0.0}, {fp::unfused_mul(s_hi, c), fp::unfused_mul(s_lo, c)});   // c σ² exact (c = ½, −1)
            if (y.hi > 1400)
                return std::numeric_limits<T>::infinity();
            if (y.hi < -1500)
                return 0;
            return static_cast<T>(detail::rounded(detail::exp_scaled(y.hi, y.lo)));
        }

        // z = (log x − μ)/σ en double-double.
        constexpr detail::sd::double_double standard(double x) const noexcept
        {
            namespace fp = detail::sd;
            auto const [l_hi, l_lo] = detail::log_precise(x);
            auto const [d, d_error] = fp::two_sum(l_hi, -double(mu_));
            auto const [n_hi, n_lo] = fp::fast_two_sum(d, d_error + l_lo);
            if (n_hi == 0)
                return {0.0, 0.0};
            bool const negative = n_hi < 0;
            detail::scaled const q = detail::normalized(negative ? -n_hi : n_hi, negative ? -n_lo : n_lo) / double(sigma_);
            auto const [hi, lo] = detail::unscaled(q);
            return negative ? fp::double_double{-hi, -lo} : fp::double_double{hi, lo};
        }

        // Φ(z) (ou 1 − Φ(z)) = erfc(∓z/√2)/2.
        constexpr T distribution(T x, bool upper) const noexcept
        {
            namespace fp = detail::sd;
            double const v = x;
            if (!(v == v))
                return x;
            if (!(v > 0))
                return upper ? T(1) : T(0);
            if (v == std::numeric_limits<double>::infinity())
                return upper ? T(0) : T(1);
            auto const [z_hi, z_lo] = standard(v);
            double w_hi = z_hi, w_lo = 0;                                   // |z| immense : seul le signe compte
            if (z_hi != 0 && detail::magnitude(z_hi) < 0x1p500)
            {
                auto const [m, m_error] = fp::two_product(z_hi, detail::inv_sqrt2_hi);
                auto const [h, l] = fp::fast_two_sum(m, m_error + (fp::unfused_mul(z_hi, detail::inv_sqrt2_lo) + fp::unfused_mul(z_lo, detail::inv_sqrt2_hi)));
                w_hi = h;
                w_lo = l;
            }
            return static_cast<T>(upper ? detail::half_erfc(w_hi, w_lo) : detail::half_erfc(-w_hi, -w_lo));
        }

        T mu_, sigma_;
    };
}
