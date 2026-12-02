#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>
#include <wsl/probability/detail/exact.hpp>

// Loi binomiale : nombre de succès en n épreuves de Bernoulli indépendantes de
// paramètre p, P(X = k) = C(n, k) p^k (1 − p)^(n−k), 0 <= k <= n.
//
//   wsl::probability::laws::binomial X({.trials = 20, .p = 0.3});
//   X.mean(); X.pmf(6); X.log_pmf(6);
//
// Masse : décomposition de Loader (voir detail/loader.hpp),
//   e^{δ(n) − δ(k) − δ(n−k) − bd0(k, np) − bd0(n−k, n(1−p))} √(n / (2π k (n−k))),
// np et n(1 − p) en double-double, un seul arrondi. Répartition P(X <= k) =
// 1 − I_p(k + 1, n − k) et survie I_p(k + 1, n − k) par la bêta incomplète de
// special_functions (p tel quel) ; quantile exact (voir detail/discrete.hpp).
//
// Tirage (approché, bit-exact), avec p' = min(p, 1 − p) puis symétrie :
// inversion séquentielle si n p' < 10, BTRS (rejet transformé, Hörmann 1993)
// sinon, en O(1).

#include <wsl/probability/laws/basic.hpp>
#include <wsl/random/detail/arithmetic.hpp>
#include <wsl/probability/detail/discrete.hpp>
#include <wsl/probability/detail/loader.hpp>
#include <wsl/probability/law.hpp>
#include <wsl/random/detail/float_math.hpp>

#include <cstdint>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>

namespace wsl::probability::laws
{

    template <law_number RealType = double, law_integer IntType = std::int64_t>
    class binomial : public law_interface
    {
        using I = IntType;

    public:
        using value_type = I;
        static constexpr exactness sampling = exactness::approximate;

        struct parameters
        {
            I trials;
            double p;
        };
        using param_type = parameters;
        constexpr param_type param() const { return {.trials = trials(), .p = p()}; }

        constexpr binomial(parameters q) : n_(q.trials), p_(q.p)
        {
            namespace sd = detail::sd;
            if (!(n_ >= 0) || !(p_ >= 0 && p_ <= 1))
                throw std::domain_error("wsl::probability::laws::binomial : il faut trials >= 0 et 0 <= p <= 1");
            // Tirage : p' = min(p, 1 − p).
            mirrored_ = p_ > 0.5;
            double const pp = mirrored_ ? 1 - p_ : p_, qq = 1 - pp, n = static_cast<double>(n_);
            pp_ = pp;
            if (n_ == 0 || pp == 0)
                return;
            if (sd::unfused_mul(n, pp) < 10)
            {
                start_ = wsl::random::detail::pm::exp(sd::unfused_mul(n, wsl::random::detail::pm::log1p(-pp)));
                ratio_ = pp / qq;
                return;
            }
            double const spq = wsl::random::detail::pm::sqrt(sd::unfused_mul(sd::unfused_mul(n, pp), qq));
            b_ = 1.15 + sd::unfused_mul(2.53, spq);
            a_ = (-0.0873 + sd::unfused_mul(0.0248, b_)) + sd::unfused_mul(0.01, pp);
            c_ = sd::unfused_mul(n, pp) + 0.5;
            vr_ = 0.92 - 4.2 / b_;
            alpha_ = sd::unfused_mul(2.83 + 5.1 / b_, spq);
            lpq_ = wsl::random::detail::pm::log(pp / qq);
            m_ = detail::floor_nonnegative(sd::unfused_mul(n + 1, pp));
            h_ = wsl::random::detail::pm::lgamma(m_ + 1) + wsl::random::detail::pm::lgamma((n - m_) + 1);
        }

        constexpr I trials() const noexcept { return n_; }
        constexpr double p() const noexcept { return p_; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr sets::interval<I> support(Mode...) const noexcept { return {I(0), n_}; }

        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double mean(Mode...) const noexcept { if constexpr (detail::exact_requested_v<Mode...>) return (detail::rational(n_) * detail::rational(p_)).template rounded<double>(); return detail::sd::unfused_mul(static_cast<double>(n_), p_); }
        // n p (1 − p).
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double variance(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return (detail::rational(n_) * detail::rational(p_) * (detail::rational(1.0) - detail::rational(p_))).template rounded<double>();
            if (n_ == 0 || p_ == 0 || p_ == 1)
                return 0;
            auto const [q, q_error] = detail::sd::two_sum(1.0, -p_);
            return detail::rounded(detail::normalized(static_cast<double>(n_), 0.0) * detail::normalized(p_, 0.0) * detail::normalized(q, q_error));
        }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr I mode(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return [&] { auto const m = ((detail::rational(n_) + detail::rational(1.0)) * detail::rational(p_)).floor_nonnegative(); return m > static_cast<std::uint64_t>(n_) ? n_ : static_cast<I>(m); }();
            double const m = detail::floor_nonnegative(detail::sd::unfused_mul(static_cast<double>(n_) + 1, p_));
            return m > static_cast<double>(n_) ? n_ : static_cast<I>(m);
        }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double skewness(Mode...) const noexcept
        {
            if (n_ == 0 || p_ == 0 || p_ == 1)                              // loi dégénérée : 0/0
                return std::numeric_limits<double>::quiet_NaN();
            double const q = 1 - p_;
            return (q - p_) / wsl::random::detail::pm::sqrt(detail::sd::unfused_mul(detail::sd::unfused_mul(static_cast<double>(n_), p_), q));
        }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double excess_kurtosis(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return (n_ == 0 || p_ == 0 || p_ == 1) ? std::numeric_limits<double>::quiet_NaN() : [&] { auto const pq = detail::rational(p_) * (detail::rational(1.0) - detail::rational(p_)); return ((detail::rational(1.0) - detail::rational(6.0) * pq) / (detail::rational(n_) * pq)).template rounded<double>(); }();
            if (n_ == 0 || p_ == 0 || p_ == 1)
                return std::numeric_limits<double>::quiet_NaN();
            double const pq = detail::sd::unfused_mul(p_, 1 - p_);
            return (1 - detail::sd::unfused_mul(6.0, pq)) / detail::sd::unfused_mul(static_cast<double>(n_), pq);
        }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double pmf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < 0 || k > X.n_)
                return 0;
            if (X.p_ == 0 || X.p_ == 1 || X.n_ == 0)
                return k == (X.p_ == 1 ? X.n_ : I(0)) ? 1.0 : 0.0;
            auto const [e_hi, e_lo] = X.log_mass(k);
            if (e_hi < -746)
                return 0;
            detail::scaled value = detail::exp_scaled(e_hi, e_lo);
            if (k != 0 && k != X.n_)
                value = value * X.prefactor(k);
            return detail::rounded(value);
        }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double log_pmf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < 0 || k > X.n_)
                return -std::numeric_limits<double>::infinity();
            if (X.p_ == 0 || X.p_ == 1 || X.n_ == 0)
                return k == (X.p_ == 1 ? X.n_ : I(0)) ? 0.0 : -std::numeric_limits<double>::infinity();
            auto e = X.log_mass(k);
            if (k != 0 && k != X.n_)
                e = detail::sum(e, detail::log(X.prefactor(k)));
            return e.hi + e.lo;
        }

        // P(X <= k) = 1 − I_p(k + 1, n − k).
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double cdf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < 0)
                return 0;
            if (k >= X.n_ || X.p_ == 0)
                return 1;
            if (X.p_ == 1)
                return 0;
            return wsl::random::detail::pm::ibetac(static_cast<double>(k) + 1, static_cast<double>(X.n_ - k), X.p_);
        }

        // P(X > k) = I_p(k + 1, n − k).
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double ccdf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < 0)
                return 1;
            if (k >= X.n_ || X.p_ == 0)
                return 0;
            if (X.p_ == 1)
                return 1;
            return wsl::random::detail::pm::ibeta(static_cast<double>(k) + 1, static_cast<double>(X.n_ - k), X.p_);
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
            if (u == 0 || X.p_ == 0 || X.n_ == 0)
                return 0;
            if (u == 1 || X.p_ == 1)
                return X.n_;
            double const n = static_cast<double>(X.n_), q = 1 - X.p_;
            double const z = detail::normal_quantile_guess(u);
            double const mean = sd::unfused_mul(n, X.p_);
            double guess = (mean + sd::unfused_mul(z, wsl::random::detail::pm::sqrt(sd::unfused_mul(mean, q))))
                         + sd::unfused_mul(sd::unfused_mul(z, z) - 1.0, q - X.p_) / 6;     // Cornish–Fisher
            guess = guess < 0 ? 0 : guess > n ? n : guess;
            auto const ge = [&](I k) {                                      // P(X <= k) >= u
                if (k >= X.n_)
                    return true;
                auto const [value, complement] = sd::incomplete_beta(static_cast<double>(k) + 1, static_cast<double>(X.n_ - k), X.p_);
                return detail::at_least(value, complement, u);              // complement : value = 1 − I = F
            };
            return detail::smallest_true(static_cast<I>(guess), I(0), X.n_, ge);
        }

        template <std::uniform_random_bit_generator G>
        constexpr I sample(G& g) const
        {
            auto const& X = *this;
            namespace sd = detail::sd;
            if (X.n_ == 0 || X.pp_ == 0)
                return X.mirrored_ ? X.n_ : I(0);
            double const n = static_cast<double>(X.n_);
            I k = 0;
            if (X.b_ == 0)                                                  // inversion : P(X <= k) >= U
            {
                double const u = random::uniform_real<double>(g, wsl::exact);
                double probability = X.start_, sum = probability;
                while (u > sum && k < X.n_ && probability > 0)
                {
                    probability = sd::unfused_mul(sd::unfused_mul(probability, X.ratio_), static_cast<double>(X.n_ - k)) / static_cast<double>(k + 1);
                    ++k;
                    sum = sum + probability;
                }
            }
            else                                                            // BTRS
            {
                for (;;)
                {
                    double const u = random::uniform_real<double>(g, wsl::exact) - 0.5;
                    double v = random::uniform_real<double>(g, wsl::exact);
                    double const us = 0.5 - (u < 0 ? -u : u);
                    if (us == 0)
                        continue;
                    double const kd = sd::unfused_mul(sd::unfused_mul(2.0, X.a_) / us + X.b_, u) + X.c_;
                    if (!(kd >= 0) || kd >= n + 1)
                        continue;
                    double const kf = detail::floor_nonnegative(kd);
                    if (us >= 0.07 && v <= X.vr_)
                    {
                        k = static_cast<I>(kf);
                        break;
                    }
                    v = wsl::random::detail::pm::log(sd::unfused_mul(v, X.alpha_) / (X.a_ / sd::unfused_mul(us, us) + X.b_));
                    double const bound = (X.h_ - wsl::random::detail::pm::lgamma(kf + 1)) - wsl::random::detail::pm::lgamma((n - kf) + 1)
                                       + sd::unfused_mul(kf - X.m_, X.lpq_);
                    if (v <= bound)
                    {
                        k = static_cast<I>(kf);
                        break;
                    }
                }
            }
            return X.mirrored_ ? static_cast<I>(X.n_ - k) : k;
        }

        // Identité de l'algèbre (décision 56) : B(n₁, p) ∗ B(n₂, p) = B(n₁ + n₂, p) (même p) ; vide sinon.
        friend constexpr std::optional<binomial> convolution(binomial const& X, binomial const& Y) noexcept
        {
            if (!(X.p() == Y.p()) || X.trials() > std::numeric_limits<I>::max() - Y.trials())
                return std::nullopt;
            return binomial({.trials = static_cast<I>(X.trials() + Y.trials()), .p = X.p()});
        }

        friend constexpr bool operator==(binomial const& a, binomial const& b) noexcept { return a.n_ == b.n_ && a.p_ == b.p_; }

    private:
        // Exposant de la masse, en double-double : n log(1 − p) (k = 0), n log p
        // (k = n), sinon δ(n) − δ(k) − δ(n−k) − bd0(k, np) − bd0(n−k, n(1−p)).
        constexpr detail::sd::double_double log_mass(I k) const noexcept
        {
            namespace sd = detail::sd;
            auto const nn = detail::exact_split(static_cast<std::uint64_t>(n_));
            if (k == 0)
                return detail::times(nn, detail::log1p_dd(-p_));
            if (k == n_)
                return detail::times(nn, detail::log_precise(p_));
            double const n = static_cast<double>(n_), x = static_cast<double>(k), y = static_cast<double>(n_ - k);
            auto const [q, q_error] = sd::two_sum(1.0, -p_);
            auto const np = detail::product(n, p_);
            auto const [nq1, nq1_error] = detail::product(n, q);
            auto const [nq_hi, nq_lo] = sd::fast_two_sum(nq1, nq1_error + sd::unfused_mul(n, q_error));
            auto e = detail::stirling_error(n);
            e = detail::sum(e, detail::negated(detail::stirling_error(x)));
            e = detail::sum(e, detail::negated(detail::stirling_error(y)));
            e = detail::sum(e, detail::negated(detail::deviance(x, np.hi, np.lo)));
            e = detail::sum(e, detail::negated(detail::deviance(y, nq_hi, nq_lo)));
            return e;
        }

        // √(n / (2π k (n − k))), 0 < k < n.
        constexpr detail::scaled prefactor(I k) const noexcept
        {
            detail::scaled const r = detail::normalized(static_cast<double>(n_), 0.0)
                                   / (detail::normalized(static_cast<double>(k), 0.0) * detail::normalized(static_cast<double>(n_ - k), 0.0));
            return detail::sqrt(r) * detail::normalized(detail::inv_sqrt_2pi_hi, detail::inv_sqrt_2pi_lo);
        }

        I n_;
        double p_;
        bool mirrored_ = false;                                             // tirage : p > 1/2, X = n − X'
        double pp_ = 0, start_ = 0, ratio_ = 0;                             // p' ; inversion
        double a_ = 0, b_ = 0, c_ = 0, vr_ = 0, alpha_ = 0, lpq_ = 0, m_ = 0, h_ = 0;   // BTRS
    };

    // Binomiale sur les nombres rigoureux (décisions 67 et 77 ; #109) : masses, répartition et
    // moments exacts dans P (C(n, k) p^k (1 − p)^(n−k)), quantile entier, entropie réelle.
    template <detail::rigorous::rigorous_real P, law_integer I>
    class binomial<P, I> : public law_interface
    {
        using Z = detail::rigorous::integer_t<P>;

    public:
        using real_type = P;
        using value_type = I;
        static constexpr exactness sampling = exactness::exact;

        struct parameters
        {
            I trials;
            P p;
        };
        using param_type = parameters;
        param_type param() const { return {.trials = n_, .p = p_}; }

        binomial(parameters q) : n_(q.trials), p_(q.p)
        {
            if (n_ < 0)
                throw std::domain_error("wsl::probability::laws::binomial : trials doit être >= 0");
            detail::rigorous::check_probability(p_, "wsl::probability::laws::binomial : p doit être dans [0, 1]");
        }

        I trials() const { return n_; }
        P p() const { return p_; }
        sets::interval<I> support() const { return {I(0), n_}; }
        P mean() const { return P(n_) * p_; }
        P variance() const { return P(n_) * p_ * (P(1) - p_); }

        P pmf(I k) const
        {
            if (k < 0 || n_ < k)
                return P(0);
            Z c(1);                                                           // C(n, k), exact
            for (I j = 0; j < k; ++j)
                c = div_euclid(c * Z(n_ - j), Z(j + 1));
            return P(c) * detail::rigorous::power(p_, static_cast<std::int64_t>(k)) * detail::rigorous::power(P(1) - p_, static_cast<std::int64_t>(n_ - k));
        }
        detail::rigorous::real_t<P> log_pmf(I k) const
        {
            P const m = pmf(k);
            if (detail::rigorous::decided(m == P(0)))
                throw std::domain_error("wsl::probability::laws::binomial : log_pmf hors du support");
            return log(detail::rigorous::real_t<P>(m));
        }
        P cdf(I k) const
        {
            if (k < 0)
                return P(0);
            if (n_ <= k)
                return P(1);
            P s(0);
            for (I j = 0; j <= k; ++j)
                s = s + pmf(j);
            return s;
        }
        P ccdf(I k) const { return P(1) - cdf(k); }
        template <detail::rigorous::exact_argument X>
        I quantile(X const& u) const
        {
            using R = detail::rigorous::closure_t<P, X>;
            detail::rigorous::check_open_probability(R(u), "binomial");
            return detail::rigorous::discrete_quantile([&](I k) { return R(cdf(k)); }, I(0), n_, R(u));
        }
        detail::rigorous::real_t<P> entropy() const
        {
            using R = detail::rigorous::real_t<P>;
            R h(0);
            for (I k = 0; k <= n_; ++k)
            {
                P const m = pmf(k);
                if (!detail::rigorous::decided(m == P(0)))
                    h = h - R(m) * log(R(m));
            }
            return h;
        }
        template <class G>
        I sample(G& g) const
        {
            auto const U = detail::rigorous::uniform_of(g);
            return detail::rigorous::discrete_quantile([&](I k) { return detail::rigorous::real_t<P>(cdf(k)); }, I(0), n_, U);
        }

        friend bool operator==(binomial const& a, binomial const& b) { return a.n_ == b.n_ && detail::rigorous::decided(a.p_ == b.p_); }

    private:
        I n_;
        P p_;
    };
}
