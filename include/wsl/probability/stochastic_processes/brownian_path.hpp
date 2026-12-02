#pragma once

// La trajectoire brownienne d'une issue ω (design/interfaces.md, décisions 73, 79 et 80 ; #111,
// étape 5) : construction de Lévy, fonction de ω seule, lisible en tout instant et dans n'importe
// quel ordre. Les valeurs aux puissances de deux, W(1) = Z₀, W(2^(m+1)) = W(2^m) + 2^(m/2) Z₍ₘ₊₁₎,
// puis, sur un intervalle [a, b] de la hiérarchie dyadique, le point milieu c du pont :
// W(c) = (W(a) + W(b))/2 + √((b − a)/4) Z_c. Chaque normale Z_c est lue dans un sous-flux du flux de
// la variable, à la clé de son nœud (le point c) : la valeur en t ne dépend que de ω et de t.
//
// Tout double est dyadique : W(t) s'obtient en un nombre fini de niveaux (environ 53 plus
// l'exposant de t). En `double`, normales approchées ; en réel exact (wsl::exact), normales exactes
// paresseuses et √ exacte : W(t) est un réel exact pour tout instant dyadique (décision 80 ; un
// instant non dyadique n'a pas d'encadrement certain par cette construction).

#include <wsl/probability/detail/rigorous.hpp>
#include <wsl/probability/laws/normal.hpp>
#include <wsl/random/detail/float_math.hpp>
#include <wsl/random/detail/lazy.hpp>
#include <wsl/random/engines.hpp>

#include <bit>
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace wsl::probability::detail::levy
{
    constexpr std::uint64_t mix(std::uint64_t z) noexcept
    {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9;
        z = (z ^ (z >> 27)) * 0x94d049bb133111eb;
        return z ^ (z >> 31);
    }
    // Le sous-flux du nœud : W(2^m) (top) ou le point milieu c.
    inline random::engines::splitmix64 node_stream(std::uint64_t state, double point, bool top)
    {
        std::uint64_t const key = std::bit_cast<std::uint64_t>(point) ^ (top ? 0x7f4a7c159e3779b9 : 0);
        return random::engines::splitmix64(mix(state ^ mix(key + 0x9e3779b97f4a7c15)));
    }

    // W(t) : Value est double (normales approchées) ou wsl::real (normales exactes).
    template <class Value, class Normal, class Scale>
    Value walk(double t, Normal normal, Scale scale)
    {
        if (!(t >= 0) || t == std::numeric_limits<double>::infinity())
            throw std::domain_error("wsl::probability : instant d'une trajectoire brownienne : t >= 0 fini");
        if (t == 0)
            return Value(0);
        // Les puissances de deux qui encadrent t : [lo, hi] = [0, 1] ou [2^m, 2^(m+1)].
        Value at_one = normal(1.0, true);
        double lo = 0, hi = 1;
        Value w_lo = Value(0), w_hi = at_one;
        int m = 0;
        while (hi < t)
        {
            lo = hi;
            w_lo = w_hi;
            hi = 2 * hi;
            w_hi = w_hi + scale(m) * normal(hi, true);                   // W(2^(m+1)) = W(2^m) + 2^(m/2) Z
            ++m;
        }
        if (t == hi)
            return w_hi;
        // Pont dyadique jusqu'à t ; (b − a)/4 = 2^e, e = log2(b − a) − 2.
        for (;;)
        {
            double const c = lo + (hi - lo) / 2;
            int const e = std::ilogb(hi - lo) - 2;
            Value const w_c = (w_lo + w_hi) / 2 + scale(e) * normal(c, false);
            if (c == t)
                return w_c;
            if (t < c)
            {
                hi = c;
                w_hi = w_c;
            }
            else
            {
                lo = c;
                w_lo = w_c;
            }
        }
    }
}

namespace wsl::probability::stochastic_processes
{
    // La trajectoire x₀ + μ t + σ W(t) d'une issue : t ↦ valeur, en double ou en réel exact.
    class brownian_path
    {
    public:
        constexpr brownian_path(std::uint64_t state, double drift, double volatility, double start) noexcept
            : state_(state), mu_(drift), sigma_(volatility), x0_(start)
        {
        }

        // La valeur en t (normales approchées).
        double operator()(double t) const
        {
            double const w = detail::levy::walk<double>(
                t,
                [&](double point, bool top) {
                    auto s = detail::levy::node_stream(state_, point, top);
                    return double(probability::detail::sample(laws::normal<>(), s));
                },
                [](int e) { return std::ldexp(e % 2 == 0 ? 1.0 : 1.4142135623730951, e % 2 == 0 ? e / 2 : (e - 1) / 2); });
            return x0_ + mu_ * t + sigma_ * w;
        }

        // La valeur exacte en t (dyadique : tout double), en réel : normales exactes paresseuses.
        wsl::real exact(double t) const
        {
            using R = wsl::real;
            R const w = detail::levy::walk<R>(
                t,
                [&](double point, bool top) {
                    auto s = detail::levy::node_stream(state_, point, top);
                    auto const v = random::detail::exact_half_normal(s);
                    bool const negative = (random::random_bits(s) >> 63) != 0;
                    R const z = probability::detail::rigorous::lazy_of(v, s);
                    return negative ? -z : z;
                },
                [](int e) {
                    R const p = probability::detail::real_draws::power_of_two(e % 2 == 0 ? e / 2 : (e - 1) / 2);
                    return e % 2 == 0 ? p : p * sqrt(R(2));
                });
            return R(x0_) + R(mu_) * R(t) + R(sigma_) * w;
        }

        friend bool operator==(brownian_path const&, brownian_path const&) = default;

    private:
        std::uint64_t state_;
        double mu_, sigma_, x0_;
    };

    // Brownien géométrique s₀ e^(X(t)), X brownien de dérive μ − σ²/2 (décision 81).
    class geometric_brownian_path
    {
    public:
        geometric_brownian_path(brownian_path logarithm, double start) : log_(logarithm), s0_(start) {}
        double operator()(double t) const { return s0_ * random::detail::pm::exp(log_(t)); }
        wsl::real exact(double t) const { return wsl::real(s0_) * exp(log_.exact(t)); }
        friend bool operator==(geometric_brownian_path const&, geometric_brownian_path const&) = default;

    private:
        brownian_path log_;
        double s0_;
    };

    // Pont brownien de (t₀, a) à (T, b), volatilité σ : a + r (b − a) + σ (W(t) − W(t₀) − r (W(T) − W(t₀))),
    // r = (t − t₀)/(T − t₀), W la trajectoire standard de l'issue (instants t − t₀ si t₀ < 0).
    class brownian_bridge_path
    {
    public:
        brownian_bridge_path(brownian_path standard, double t0, double a, double T, double b, double sigma)
            : w_(standard), t0_(t0), a_(a), T_(T), b_(b), sigma_(sigma)
        {
        }
        double operator()(double t) const
        {
            check(t);
            double const r = (t - t0_) / (T_ - t0_);
            double const w0 = w_(origin(t0_)), wt = w_(origin(t)), wT = w_(origin(T_));
            return a_ + r * (b_ - a_) + sigma_ * ((wt - w0) - r * (wT - w0));
        }
        wsl::real exact(double t) const
        {
            check(t);
            using R = wsl::real;
            R const r = (R(t) - R(t0_)) / (R(T_) - R(t0_));
            R const w0 = w_.exact(origin(t0_)), wt = w_.exact(origin(t)), wT = w_.exact(origin(T_));
            return R(a_) + r * (R(b_) - R(a_)) + R(sigma_) * ((wt - w0) - r * (wT - w0));
        }
        friend bool operator==(brownian_bridge_path const&, brownian_bridge_path const&) = default;

    private:
        void check(double t) const
        {
            if (!(t >= t0_ && t <= T_))
                throw std::domain_error("wsl::probability : pont brownien, il faut t0 <= t <= T");
        }
        double origin(double t) const { return t0_ >= 0 ? t : t - t0_; }
        brownian_path w_;
        double t0_, a_, T_, b_, sigma_;
    };

    // Ornstein–Uhlenbeck par changement de temps : μ + e^(−θt)(x₀ − μ) + σ e^(−θt)/√(2θ) W(e^(2θt) − 1).
    // Approché seulement : l'instant e^(2θt) − 1 n'est pas dyadique (décision 80).
    class ornstein_uhlenbeck_path
    {
    public:
        ornstein_uhlenbeck_path(brownian_path standard, double theta, double mean, double sigma, double start)
            : w_(standard), theta_(theta), mu_(mean), sigma_(sigma), x0_(start)
        {
        }
        double operator()(double t) const
        {
            namespace pm = random::detail::pm;
            if (!(t >= 0))
                throw std::domain_error("wsl::probability : Ornstein–Uhlenbeck, il faut t >= 0");
            double const a = pm::exp(-theta_ * t), u = pm::expm1(2 * theta_ * t);
            return mu_ + a * (x0_ - mu_) + sigma_ * a / pm::sqrt(2 * theta_) * w_(u);
        }
        friend bool operator==(ornstein_uhlenbeck_path const&, ornstein_uhlenbeck_path const&) = default;

    private:
        brownian_path w_;
        double theta_, mu_, sigma_, x0_;
    };

    // La loi de W_t pour la variable B.at(t) (décision 73) : normale N(x₀ + μ t, σ² t), tirée dans
    // la trajectoire de B (même flux) ; Cov(B.at(s), B.at(t)) = σ² min(s, t).
    class brownian_value : public law_interface
    {
    public:
        using value_type = double;
        static constexpr exactness sampling = exactness::exact;

        brownian_value(double t, double drift, double volatility, double start)
            : t_(t), mu_(drift), sigma_(volatility), x0_(start),
              law_(laws::normal<>({.mean = start + drift * t, .stddev = std::nullopt, .variance = volatility * volatility * t}))
        {
            if (!(t > 0))
                throw std::domain_error("wsl::probability : B.at(t), il faut t > 0");
        }

        double time() const noexcept { return t_; }
        double kernel_scale() const noexcept { return sigma_ * sigma_; }      // Cov = σ² min(s, t)
        double mean() const { return law_.mean(); }
        double variance() const { return sigma_ * sigma_ * t_; }
        double pdf(double x) const { return law_.pdf(x); }
        double cdf(double x) const { return law_.cdf(x); }
        double ccdf(double x) const { return law_.ccdf(x); }
        double quantile(double p) const { return law_.quantile(p); }

        // Dans la trajectoire de l'issue : exact (arrondi correct du réel) ou approché.
        template <class G>
        double sample(G& g) const
        {
            return static_cast<double>(real_sample(g));
        }
        template <class G>
        double sample(G& g, wsl::detail::approximate_t) const
        {
            return path(g)(t_);
        }
        template <class G>
        wsl::real real_sample(G& g) const
        {
            return path(g).exact(t_);
        }

        friend bool operator==(brownian_value const& a, brownian_value const& b)
        {
            return a.t_ == b.t_ && a.mu_ == b.mu_ && a.sigma_ == b.sigma_ && a.x0_ == b.x0_;
        }

    private:
        template <class G>
        brownian_path path(G& g) const
        {
            return brownian_path(probability::detail::real_draws::stream_state(g), mu_, sigma_, x0_);
        }
        double t_, mu_, sigma_, x0_;
        laws::normal<> law_;
    };
}
