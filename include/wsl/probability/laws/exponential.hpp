#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>
#include <wsl/probability/detail/exact.hpp>

// Loi exponentielle de paramètre λ > 0 (rate) : densité λ e^{−λx} sur [0, +∞).
//
//   wsl::probability::laws::exponential X({.rate = 2});
//   X.mean(); X.cdf(1.0); X.quantile(0.5);
//
// Tirage exact : E exponentielle de paramètre 1 tirée exactement (von Neumann,
// réel paresseux), puis l'arrondi correct de E/λ — la valeur tirée suit donc la
// loi exacte arrondie au flottant le plus proche. Tirage rapide () :
// inversion, −log(U)/λ, deux arrondis.
//
// Densité, répartition, survie, quantile : λx en double-double (produit exact),
// exp, expm1 et log1p à argument double-double, un seul arrondi final ; erreur
// mesurée sous 0,51 ulp (tests/test_random_precision.cpp).

#include <wsl/probability/laws/basic.hpp>
#include <wsl/random/detail/arithmetic.hpp>
#include <wsl/random/detail/rational.hpp>
#include <wsl/random/detail/lazy.hpp>
#include <wsl/probability/law.hpp>
#include <wsl/random/uniform.hpp>
#include <wsl/random/detail/float_math.hpp>

#include <limits>
#include <optional>
#include <random>
#include <stdexcept>

namespace wsl::probability::laws
{
    template <law_real T>
    class gamma;                                                            // E ∗ E (laws/gamma.hpp, inclus à la fin)

    template <law_number RealType = double>
    class exponential : public law_interface
    {
        using T = RealType;

    public:
        using value_type = T;
        static constexpr exactness sampling = exactness::exact;

        // Intensité .rate ou échelle .scale (l'une des deux au plus ; aucune : λ = 1), double ou
        // rnd::ratio(a, b) : exactes toutes deux (λ rationnel, voir detail/rational.hpp).
        struct parameters
        {
            std::optional<random::ratio> rate = std::nullopt, scale = std::nullopt;
        };
        using param_type = parameters;
        constexpr param_type param() const
        {
            auto const [r, s] = detail::parameters_of(lambda_);
            return {.rate = r, .scale = s};
        }

        constexpr exponential() : exponential(parameters{}) {}
        constexpr exponential(parameters p)
            : lambda_(detail::rate_of(p.rate, p.scale, "wsl::probability::laws::exponential : il faut .rate ou .scale (pas les deux), > 0 et finis")),
              rate_(lambda_.as_double())
        {
        }

        // λ et 1/λ arrondis (exacts quand ils sont des doubles).
        constexpr T rate() const noexcept { return static_cast<T>(rate_ != 0 ? rate_ : detail::rounded(lambda_.value())); }
        constexpr T scale() const noexcept { return static_cast<T>(detail::rounded(per_lambda(detail::normalized(1.0, 0.0)))); }
        constexpr detail::exact_rate const& exact_rate() const noexcept { return lambda_; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr sets::interval<T> support(Mode...) const noexcept { return {T(0), std::numeric_limits<T>::infinity()}; }

        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T mean(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return (detail::rational(1.0) / detail::rational(lambda_)).template rounded<T>();
            return static_cast<T>(rate_ != 0 ? 1.0 / rate_ : detail::rounded(per_lambda(detail::normalized(1.0, 0.0))));
        }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T variance(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return (detail::rational(1.0) / (detail::rational(lambda_) * detail::rational(lambda_))).template rounded<T>();
            return static_cast<T>(detail::rounded(per_lambda(per_lambda(detail::normalized(1.0, 0.0)))));
        }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T median(Mode...) const noexcept
        {
            return static_cast<T>(detail::rounded(per_lambda(detail::normalized(detail::sd::ln2_hi, detail::sd::ln2_lo))));
        }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T mode(Mode...) const noexcept { return 0; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T skewness(Mode...) const noexcept { return 2; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T excess_kurtosis(Mode...) const noexcept { return 6; }
        // 1 − log λ.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T entropy(Mode...) const noexcept
        {
            auto const [hi, lo] = log_lambda();
            auto const [s, s_error] = detail::sd::two_sum(1.0, -hi);
            return static_cast<T>(s + (s_error - lo));
        }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T pdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            double const v = x;
            if (!(v >= 0))
                return v == v ? T(0) : x;
            double const y = X.approximate_product(v);                      // λx arrondi : pour choisir le régime
            if (y > 1460)                                                   // λ e^{−λx} < 2^-1075, +∞ compris
                return 0;
            if (y < 0x1p-900)                                               // λ (1 − λx) s'arrondit à λ
                return X.rate();
            auto const [p, p_error] = X.product(v);
            return static_cast<T>(detail::rounded(detail::exp_scaled(-p, -p_error) * X.lambda_scaled()));
        }

        // log λ − λx.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T log_pdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            double const v = x;
            if (!(v >= 0))
                return v == v ? -std::numeric_limits<T>::infinity() : x;
            double const y = X.approximate_product(v);
            if (y > 0x1p100)                                                // log λ sous le demi-ulp
                return static_cast<T>(-y);
            auto const [hi, lo] = X.log_lambda();
            if (y < 0x1p-900)
                return static_cast<T>(hi + lo);
            auto const [p, p_error] = X.product(v);
            auto const [s, s_error] = detail::sd::two_sum(hi, -p);
            return static_cast<T>(s + ((s_error + lo) - p_error));
        }

        // 1 − e^{−λx} = −expm1(−λx).
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T cdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            double const v = x;
            if (!(v > 0))
                return v == v ? T(0) : x;
            double const y = X.approximate_product(v);
            if (y > 40)                                                     // e^{−40} < 2^-57
                return 1;
            if (y < 0x1p-900)                                               // λx − (λx)²/2 s'arrondit à λx
                return static_cast<T>(y);
            auto const [p, p_error] = X.product(v);
            return static_cast<T>(-detail::expm1_dd(-p, -p_error));
        }

        // e^{−λx}.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T ccdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            double const v = x;
            if (!(v > 0))
                return v == v ? T(1) : x;
            double const y = X.approximate_product(v);
            if (y > 746)                                                    // < 2^-1076
                return 0;
            if (y < 0x1p-900)
                return 1;
            auto const [p, p_error] = X.product(v);
            return static_cast<T>(detail::rounded(detail::exp_scaled(-p, -p_error)));
        }

        // −log(1 − p)/λ.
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
            auto const [hi, lo] = detail::log1p_dd(-p);
            return static_cast<T>(detail::rounded(X.per_lambda(detail::normalized(-hi, -lo))));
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
            auto const [hi, lo] = detail::log_precise(q);                   // x = −log q / λ
            return static_cast<T>(detail::rounded(X.per_lambda(detail::normalized(-hi, -lo))));
        }

        template <std::uniform_random_bit_generator G>
        constexpr T sample(G& g) const
        {
            auto const& X = *this;
            detail::lazy_real v = detail::exact_exponential(g);
            if (X.rate_ != 0)
                return detail::round_lazy<T>(0.0, 1.0, X.rate_, false, v, g);
            auto const f = X.lambda_.sampling_factors();                     // V/λ = V σ / d, exact
            return detail::round_lazy<T>(0.0, f.sigma, f.divisor, false, v, g);
        }

        // Inversion : −log(U)/λ, U uniforme dans (0, 1) (approché, bit-exact).
        template <std::uniform_random_bit_generator G>
        constexpr T sample(G& g, wsl::detail::approximate_t) const
        {
            auto const& X = *this;
            double const e = -wsl::random::detail::pm::log(detail::uniform_positive(g));
            return static_cast<T>(X.rate_ != 0 ? e / X.rate_ : detail::rounded(X.per_lambda(detail::normalized(e, 0.0))));
        }

        // Identités de l'algèbre (décision 56) : c X (c > 0, sans translation) est E(λ/c), λ/c
        // exact ; vide sinon. E(λ) ∗ E(λ) = gamma(2, λ) (même intensité exacte), vide sinon.
        constexpr std::optional<exponential> pushforward(measure_theory::affine_map f) const noexcept
        {
            if (!(f.shift == 0 && f.scale > 0))
                return std::nullopt;
            auto const l = exact_rate().divided(f.scale);
            if (!l)
                return std::nullopt;
            auto const [r, s] = detail::parameters_of(*l);
            return exponential({.rate = r, .scale = s});
        }
        friend constexpr std::optional<gamma<T>> convolution(exponential const& X, exponential const& Y) noexcept
        {
            if (!(X.exact_rate() == Y.exact_rate()))
                return std::nullopt;
            auto const [r, s] = detail::parameters_of(X.exact_rate());
            return gamma<T>({.rate = r, .scale = s, .shape = T(2)});
        }

        friend constexpr bool operator==(exponential const& a, exponential const& b) noexcept { return a.lambda_ == b.lambda_; }

    private:
        // λx en double-double (x > 0 fini), et arrondi (x > 0, +∞ compris) ; voie rapide si λ est un double.
        constexpr detail::sd::double_double product(double x) const noexcept
        {
            if (rate_ != 0)
            {
                auto const [p, p_error] = detail::balanced_product(rate_, x);
                return {p, p_error};
            }
            return detail::unscaled(lambda_.times(detail::normalized(x, 0.0)));
        }
        constexpr double approximate_product(double x) const noexcept
        {
            if (rate_ != 0)
                return rate_ * x;
            return detail::is_finite(x) ? detail::rounded(lambda_.times(detail::normalized(x, 0.0))) : x;
        }
        constexpr detail::scaled lambda_scaled() const noexcept { return rate_ != 0 ? detail::normalized(rate_, 0.0) : lambda_.value(); }
        constexpr detail::scaled per_lambda(detail::scaled const& v) const noexcept { return rate_ != 0 ? v / rate_ : lambda_.per(v); }
        constexpr detail::sd::double_double log_lambda() const noexcept { return rate_ != 0 ? detail::log_precise(rate_) : lambda_.log(); }

        detail::exact_rate lambda_;
        double rate_ = 0;                                                   // λ s'il est un double (sinon 0)
    };

    // Exponentielle sur les nombres rigoureux (#109) : densité λ e^{−λx} sur [0, +∞) ; moments dans
    // P, densité, répartition, quantile réels.
    template <detail::rigorous::rigorous_real P>
    class exponential<P> : public law_interface
    {
        using R = detail::rigorous::real_t<P>;

    public:
        using real_type = P;
        using value_type = R;
        static constexpr exactness sampling = exactness::exact;

        // Intensité .rate ou échelle .scale (l'une des deux au plus ; aucune : λ = 1).
        struct parameters
        {
            std::optional<P> rate = std::nullopt, scale = std::nullopt;
        };
        using param_type = parameters;
        param_type param() const { return {.rate = lambda_, .scale = std::nullopt}; }

        exponential() : exponential(parameters{}) {}
        exponential(parameters q) : lambda_(q.rate ? *q.rate : q.scale ? P(1) / *q.scale : P(1))
        {
            if ((q.rate && q.scale) || !detail::rigorous::decided(P(0) < lambda_))
                throw std::domain_error("wsl::probability::laws::exponential : il faut .rate ou .scale (pas les deux), > 0");
        }

        P rate() const { return lambda_; }
        P scale() const { return P(1) / lambda_; }
        sets::interval<R> support() const { return {R(0), wsl::infinity}; }
        P mean() const { return P(1) / lambda_; }
        P variance() const { return P(1) / (lambda_ * lambda_); }
        P mode() const { return P(0); }
        P skewness() const { return P(2); }
        P excess_kurtosis() const { return P(6); }
        R median() const { return log(R(2)) / R(lambda_); }
        R entropy() const { return R(1) - log(R(lambda_)); }

        template <detail::rigorous::exact_argument X>
        R pdf(X const& x) const
        {
            if (detail::rigorous::decided(R(x) < R(0)))
                return R(0);
            return R(lambda_) * exp(-R(lambda_) * R(x));
        }
        template <detail::rigorous::exact_argument X>
        R log_pdf(X const& x) const
        {
            if (detail::rigorous::decided(R(x) < R(0)))
                throw std::domain_error("wsl::probability::laws::exponential : log_pdf hors du support");
            return log(R(lambda_)) - R(lambda_) * R(x);
        }
        template <detail::rigorous::exact_argument X>
        R cdf(X const& x) const
        {
            if (detail::rigorous::decided(R(x) <= R(0)))
                return R(0);
            return R(1) - exp(-R(lambda_) * R(x));
        }
        template <detail::rigorous::exact_argument X>
        R ccdf(X const& x) const
        {
            if (detail::rigorous::decided(R(x) <= R(0)))
                return R(1);
            return exp(-R(lambda_) * R(x));
        }
        // −ln(1 − p)/λ, p ∈ (0, 1).
        template <detail::rigorous::exact_argument X>
        R quantile(X const& p) const
        {
            detail::rigorous::check_open_probability(R(p), "exponential");
            return -log(R(1) - R(p)) / R(lambda_);
        }
        template <detail::rigorous::exact_argument X>
        R cquantile(X const& q) const
        {
            detail::rigorous::check_open_probability(R(q), "exponential");
            return -log(R(q)) / R(lambda_);
        }
        template <class G>
        R sample(G& g) const
        {
            auto const v = random::detail::exact_exponential(g);            // von Neumann, paresseux
            return detail::rigorous::lazy_of(v, g) / R(lambda_);
        }

        friend bool operator==(exponential const& a, exponential const& b) { return detail::rigorous::decided(a.lambda_ == b.lambda_); }

    private:
        P lambda_;
    };
}

#include <wsl/probability/laws/gamma.hpp>
