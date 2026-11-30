#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>
#include <wsl/probability/detail/exact.hpp>

// Loi binomiale négative : nombre d'échecs avant le r-ième succès d'épreuves de Bernoulli
// de paramètre p, r > 0 réel : P(X = k) = Γ(k + r)/(k! Γ(r)) p^r (1 − p)^k, k >= 0.
//
//   wsl::probability::laws::negative_binomial X({.successes = 3.5, .p = 0.4});
//   X.mean(); X.pmf(6); X.cdf(6); X.quantile(0.99); X(g);
//
// Masse : r/(k + r) fois la masse binomiale de r succès en n = k + r épreuves (Loader,
// n réel en double-double) :
//   √(r/(2π k (k + r))) e^{δ(k + r) − δ(r) − δ(k) − bd0(r, np) − bd0(k, nq)}, un arrondi ;
// k = 0 : p^r. Répartition I_p(r, k + 1), survie 1 − I_p(r, k + 1) (bêta incomplète de
// special_functions) ; quantile exact (detail/discrete.hpp).
//
// Tirage (approché, bit-exact) : mélange gamma–Poisson, λ ~ Γ(r, (1 − p)/p), X ~ P(λ).

#include <wsl/probability/laws/basic.hpp>
#include <wsl/probability/laws/binomial.hpp>
#include <wsl/random/detail/arithmetic.hpp>
#include <wsl/probability/detail/discrete.hpp>
#include <wsl/probability/detail/loader.hpp>
#include <wsl/probability/laws/gamma.hpp>
#include <wsl/probability/law.hpp>
#include <wsl/probability/laws/poisson.hpp>
#include <wsl/random/detail/float_math.hpp>

#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>

namespace wsl::inline WSL_DEFAULTS::probability::laws
{
    template <law_integer I = std::int64_t>
    class negative_binomial : public law_interface
    {
    public:
        using value_type = I;
        static constexpr exactness sampling = exactness::approximate;

        struct parameters
        {
            double successes, p;
        };
        using param_type = parameters;
        constexpr param_type param() const { return {.successes = successes(), .p = p()}; }

        constexpr negative_binomial(parameters q) : r_(q.successes), p_(q.p)
        {
            if (!(r_ > 0) || !detail::is_finite(r_) || !(p_ > 0 && p_ <= 1))
                throw std::domain_error("wsl::probability::laws::negative_binomial : il faut successes > 0 fini et p dans (0, 1]");
        }

        constexpr double successes() const noexcept { return r_; }
        constexpr double p() const noexcept { return p_; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr interval<I> support(Mode...) const noexcept { return {I(0), std::numeric_limits<I>::max()}; }
        // r q/p
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double mean(Mode...) const noexcept { if constexpr (detail::exact_requested_v<Mode...>) return (detail::rational(r_) * (detail::rational(1.0) - detail::rational(p_)) / detail::rational(p_)).template rounded<double>(); return detail::rounded(detail::normalized(r_, 0.0) * q_scaled() / p_); }
        // r q/p²
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double variance(Mode...) const noexcept { if constexpr (detail::exact_requested_v<Mode...>) return (detail::rational(r_) * (detail::rational(1.0) - detail::rational(p_)) / (detail::rational(p_) * detail::rational(p_))).template rounded<double>(); return detail::rounded(detail::normalized(r_, 0.0) * q_scaled() / p_ / p_); }
        // (2 − p)/√(r q)
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double skewness(Mode...) const noexcept
        {
            if (p_ == 1)                                                    // loi dégénérée : 0/0
                return std::numeric_limits<double>::quiet_NaN();
            return detail::rounded(detail::normalized(2.0 - p_, 0.0) / detail::sqrt(detail::normalized(r_, 0.0) * q_scaled()));
        }
        // 6/r + p²/(r q)
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double excess_kurtosis(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return p_ == 1 ? std::numeric_limits<double>::quiet_NaN() : (detail::rational(6.0) / detail::rational(r_) + detail::rational(p_) * detail::rational(p_) / (detail::rational(r_) * (detail::rational(1.0) - detail::rational(p_)))).template rounded<double>();
            if (p_ == 1)
                return std::numeric_limits<double>::quiet_NaN();
            namespace sd = detail::sd;
            double const q = 1 - p_;
            return 6 / r_ + sd::unfused_mul(p_, p_) / sd::unfused_mul(r_, q);
        }
        // ⌊(r − 1) q/p⌋ pour r > 1, 0 sinon
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr I mode(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return (!(r_ > 1) || p_ == 1) ? I(0) : static_cast<I>(((detail::rational(r_) - detail::rational(1.0)) * (detail::rational(1.0) - detail::rational(p_)) / detail::rational(p_)).floor_nonnegative());
            if (!(r_ > 1) || p_ == 1)
                return 0;
            return static_cast<I>(detail::sd::unfused_mul(r_ - 1, 1 - p_) / p_);
        }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double pmf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < 0)
                return 0;
            if (X.p_ == 1)
                return k == 0 ? 1.0 : 0.0;
            auto const [e_hi, e_lo] = X.log_mass(k);
            if (!(e_hi > -1500))
                return 0;
            detail::scaled value = detail::exp_scaled(e_hi, e_lo);
            if (k != 0)
                value = value * X.prefactor(k);
            return detail::rounded(value);
        }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double log_pmf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < 0)
                return -std::numeric_limits<double>::infinity();
            if (X.p_ == 1)
                return k == 0 ? 0.0 : -std::numeric_limits<double>::infinity();
            auto e = X.log_mass(k);
            if (k != 0)
                e = detail::sum(e, detail::log(X.prefactor(k)));
            return e.hi + e.lo;
        }

        // P(X <= k) = I_p(r, k + 1).
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double cdf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < 0)
                return 0;
            if (X.p_ == 1)
                return 1;
            return wsl::random::detail::pm::ibeta(X.r_, static_cast<double>(k) + 1, X.p_);
        }

        // P(X > k) = 1 − I_p(r, k + 1).
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double ccdf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < 0)
                return 1;
            if (X.p_ == 1)
                return 0;
            return wsl::random::detail::pm::ibetac(X.r_, static_cast<double>(k) + 1, X.p_);
        }

        // Plus petit k tel que P(X <= k) >= u.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr I quantile(double u, Mode...) const
        {
            auto const& X = *this;
            namespace sd = detail::sd;
            if (!(u >= 0 && u <= 1))
                throw std::domain_error("wsl::probability::quantile : p doit être dans [0, 1]");
            if (u == 0 || X.p_ == 1)
                return 0;
            constexpr I top = std::numeric_limits<I>::max() < (I(1) << 62) ? std::numeric_limits<I>::max() : (I(1) << 62);
            if (u == 1)
                return top;
            double const q = 1 - X.p_;
            double const mean = sd::unfused_mul(X.r_, q) / X.p_;
            double const sd_ = wsl::random::detail::pm::sqrt(sd::unfused_mul(X.r_, q)) / X.p_;
            double const z = detail::normal_quantile_guess(u);
            double const skew = (2 - X.p_) / wsl::random::detail::pm::sqrt(sd::unfused_mul(X.r_, q));
            double guess = (mean + sd::unfused_mul(z, sd_)) + sd::unfused_mul(sd::unfused_mul(sd::unfused_mul(z, z) - 1.0, skew), sd_) / 6;   // Cornish–Fisher
            guess = guess < 0 ? 0 : guess > 0x1p61 ? 0x1p61 : guess;
            auto const ge = [&](I k) {                                      // I_p(r, k + 1) >= u
                auto const [value, complement] = sd::incomplete_beta(X.r_, static_cast<double>(k) + 1, X.p_);
                return detail::at_least(value, !complement, u);
            };
            return detail::smallest_true(static_cast<I>(guess), I(0), top, ge);
        }

        // Mélange gamma–Poisson.
        template <std::uniform_random_bit_generator G>
        constexpr I sample(G& g) const
        {
            auto const& X = *this;
            if (X.p_ == 1)
                return 0;
            double const scale = (1 - X.p_) / X.p_;
            double const lambda = detail::native_sample(gamma<double>(typename gamma<double>::parameters{.scale = scale, .shape = X.r_}), g);
            if (!(lambda > 0))
                return 0;
            return detail::native_sample(poisson<I>({.mean = lambda}), g);
        }

        friend constexpr bool operator==(negative_binomial const& a, negative_binomial const& b) noexcept { return a.r_ == b.r_ && a.p_ == b.p_; }

    private:
        // 1 − p à l'échelle (exact)
        constexpr detail::scaled q_scaled() const noexcept
        {
            auto const [q, q_error] = detail::sd::two_sum(1.0, -p_);
            return q == 0 ? detail::scaled{0.0, 0.0, 0} : detail::normalized(q, q_error);
        }

        // δ(k + r) − δ(r) − δ(k) − bd0(r, n p) − bd0(k, n q), n = k + r ; k = 0 : r log p.
        constexpr detail::sd::double_double log_mass(I k) const noexcept
        {
            namespace sd = detail::sd;
            if (k == 0)
                return detail::mul({r_, 0.0}, detail::log_precise(p_));
            double const x = static_cast<double>(k);
            auto const [n_hi, n_lo] = sd::two_sum(x, r_);
            auto const [q, q_error] = sd::two_sum(1.0, -p_);
            auto const np = detail::mul({n_hi, n_lo}, {p_, 0.0});
            auto const nq = detail::mul({n_hi, n_lo}, {q, q_error});
            auto e = detail::stirling_error(n_hi, n_lo);
            e = detail::sum(e, detail::negated(detail::stirling_error(r_)));
            e = detail::sum(e, detail::negated(detail::stirling_error(x)));
            e = detail::sum(e, detail::negated(detail::deviance(r_, np.hi, np.lo)));
            e = detail::sum(e, detail::negated(detail::deviance(x, nq.hi, nq.lo)));
            return e;
        }

        // √(r/(2π k (k + r)))
        constexpr detail::scaled prefactor(I k) const noexcept
        {
            double const x = static_cast<double>(k);
            auto const [n_hi, n_lo] = detail::sd::two_sum(x, r_);
            detail::scaled const d = detail::normalized(x, 0.0) * detail::normalized(n_hi, n_lo);
            return detail::sqrt(detail::normalized(r_, 0.0) / d) * detail::normalized(detail::inv_sqrt_2pi_hi, detail::inv_sqrt_2pi_lo);
        }

        double r_, p_;
    };
}
