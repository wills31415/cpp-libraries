#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>
#include <wsl/probability/detail/exact.hpp>

// Premières lois : uniforme continue, uniforme discrète, Bernoulli.
//
//   wsl::probability::laws::uniform X({.lower = 2, .upper = 6});              // [2, 6), double par défaut
//   wsl::probability::laws::uniform<float> Y({.lower = 0, .upper = 1});
//   wsl::probability::laws::discrete_uniform D({.lower = 1, .upper = 6});     // un dé : {1, …, 6}
//   wsl::probability::laws::bernoulli B({.p = 0.3});
//
//   X.mean(); X.variance(); X.cdf(3.0); X.quantile(0.25);
//
// Les calculs se font en double (puis un arrondi vers float pour les lois en
// float), en double-double là où c'est nécessaire pour rester sous 1 ulp.

#include <wsl/random/detail/arithmetic.hpp>
#include <wsl/probability/law.hpp>
#include <wsl/probability/detail/rigorous.hpp>
#include <wsl/random/uniform.hpp>
#include <wsl/random/detail/float_math.hpp>

#include <concepts>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace wsl::probability::laws
{
    template <class T>
    concept law_real = std::same_as<T, float> || std::same_as<T, double>;
    // Le premier argument des lois génériques (décisions 67 et 77) : un flottant, ou un corps exact.
    template <class T>
    concept law_number = law_real<T> || detail::rigorous::rigorous_real<T>;

    template <class I>
    concept law_integer = std::integral<I> && !std::same_as<I, bool> && sizeof(I) <= 8;

    // -----------------------------------------------------------------------
    // Uniforme continue sur [low, high).
    //
    // Tirage : low + U (high − low), U uniforme exact sur [0, 1), arrondi une
    // fois (high exclu) : approximate (l'arrondi du produit n'est pas celui d'un
    // réel uniforme exact sur [low, high)).
    // -----------------------------------------------------------------------
    template <law_number RealType = double>
    class uniform : public law_interface
    {
        using T = RealType;

    public:
        using value_type = T;
        static constexpr exactness sampling = exactness::approximate;

        struct bounds
        {
            T lower = 0, upper = 1;
        };
        using param_type = bounds;
        constexpr param_type param() const { return {.lower = lower(), .upper = upper()}; }

        constexpr uniform() : uniform(bounds{}) {}

        constexpr uniform(bounds b) : low_(b.lower), high_(b.upper)
        {
            if (!(low_ < high_) || !detail::is_finite(low_) || !detail::is_finite(high_))
                throw std::domain_error("wsl::probability::laws::uniform : il faut lower < upper, finis");
        }

        constexpr T lower() const noexcept { return low_; }
        constexpr T upper() const noexcept { return high_; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr sets::interval<T> support(Mode...) const noexcept { return {low_, high_}; }

        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T mean(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return ((detail::rational(low_) + detail::rational(high_)) / detail::rational(2.0)).template rounded<T>();
            double const a = low_, b = high_;
            return static_cast<T>(detail::is_finite(a + b) ? (a + b) * 0.5 : detail::sd::unfused_mul(a, 0.5) + detail::sd::unfused_mul(b, 0.5));
        }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T median(Mode...) const noexcept { if constexpr (detail::exact_requested_v<Mode...>) return ((detail::rational(low_) + detail::rational(high_)) / detail::rational(2.0)).template rounded<T>(); return mean(); }

        // (b − a)² / 12, b − a en double-double, mis à l'échelle (débordement voulu
        // seulement si le résultat déborde).
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T variance(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return ((detail::rational(high_) - detail::rational(low_)) * (detail::rational(high_) - detail::rational(low_)) / detail::rational(12.0)).template rounded<T>();
            namespace sd = detail::sd;
            auto const [d, d_error, doubled] = width();
            int const e = sd::exponent_of(d);
            double const dn = sd::scale_by_power_of_two(d, -e), dl = sd::scale_by_power_of_two(d_error, -e);
            auto const [s, s_error] = sd::two_product(dn, dn);
            double const s_lo = s_error + sd::unfused_mul(2.0, sd::unfused_mul(dn, dl));
            return static_cast<T>(sd::scale_by_power_of_two(detail::divide(s, s_lo, 12.0, 0.0), 2 * (e + doubled)));
        }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T skewness(Mode...) const noexcept { return 0; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr T excess_kurtosis(Mode...) const noexcept { if constexpr (detail::exact_requested_v<Mode...>) return (detail::rational(-6.0) / detail::rational(5.0)).template rounded<T>(); return static_cast<T>(-1.2); }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T entropy(Mode...) const noexcept
        {
            auto const [d, d_error, doubled] = width();
            return static_cast<T>(detail::log_dd(d, d_error) + (doubled ? detail::sd::ln2_hi : 0.0));
        }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T pdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            if (!(x >= X.low_ && x < X.high_))
                return 0;
            auto const [d, d_error, doubled] = X.width();
            return static_cast<T>(detail::sd::scale_by_power_of_two(detail::divide(1.0, 0.0, d, d_error), -doubled));
        }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T log_pdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            if (!(x >= X.low_ && x < X.high_))
                return -std::numeric_limits<T>::infinity();
            return -X.entropy();
        }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T cdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            if (!(x > X.low_))
                return x == x ? T(0) : x;
            if (!(x < X.high_))
                return 1;
            return static_cast<T>(detail::ratio(x, X.low_, X.high_));
        }
        // P(X > x) = (high − x)/(high − low), sans annulation.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T ccdf(T x, Mode...) const noexcept
        {
            auto const& X = *this;
            if (!(x > X.low_))
                return x == x ? T(1) : x;
            if (!(x < X.high_))
                return 0;
            return static_cast<T>(detail::ratio(-static_cast<double>(x), -static_cast<double>(X.high_), -static_cast<double>(X.low_)));
        }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr T quantile(double p, Mode...) const
        {
            auto const& X = *this;
            if (!(p >= 0 && p <= 1))
                throw std::domain_error("wsl::probability::quantile : p doit être dans [0, 1]");
            if (p == 1)
                return X.high_;
            return X.clamp(detail::interpolate(X.low_, X.high_, p));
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
                return X.high_;
            return X.clamp(-detail::interpolate(-X.high_, -X.low_, q));     // b − q (b − a), un arrondi
        }

        template <std::uniform_random_bit_generator G>
        constexpr T sample(G& g) const
        {
            auto const& X = *this;
            return X.clamp(detail::interpolate(X.low_, X.high_, random::uniform_real<double>(g, wsl::exact)));
        }

        // Identité de l'algèbre (décision 56) : a U[l, u] + b = U[a l + b, a u + b] (bornes échangées
        // si a < 0), chaque borne arrondie une fois.
        constexpr uniform pushforward(measure_theory::affine_map f) const
        {
            auto const u = static_cast<T>(detail::linear(f.scale, double(lower()), f.shift)), v = static_cast<T>(detail::linear(f.scale, double(upper()), f.shift));
            return f.scale > 0 ? uniform({.lower = u, .upper = v}) : uniform({.lower = v, .upper = u});
        }

        friend constexpr bool operator==(uniform const&, uniform const&) = default;

    private:
        // high − low = (hi + lo) · 2^doubled exactement ; sur les moitiés (doubled =
        // 1) quand la différence déborderait.
        struct difference
        {
            double hi, lo;
            int doubled;
        };
        constexpr difference width() const noexcept
        {
            double const a = low_, b = high_;
            if (detail::is_finite(b - a))
            {
                auto const [d, e] = detail::sd::two_sum(b, -a);
                return {d, e, 0};
            }
            auto const [d, e] = detail::sd::two_sum(detail::sd::unfused_mul(b, 0.5), -detail::sd::unfused_mul(a, 0.5));
            return {d, e, 1};
        }
        // Valeur arrondie dans [low, high) (l'arrondi peut atteindre high).
        constexpr T clamp(double r) const noexcept
        {
            auto const v = static_cast<T>(r);
            return v < high_ ? (v < low_ ? low_ : v) : detail::next_below(high_);
        }

        T low_, high_;
    };

    // -----------------------------------------------------------------------
    // Uniforme discrète sur {low, …, high} (bornes comprises). Tirage exact.
    // -----------------------------------------------------------------------
    template <law_number RealType = double, law_integer IntType = std::int64_t>
    class discrete_uniform : public law_interface
    {
        using I = IntType;

    public:
        using value_type = I;
        static constexpr exactness sampling = exactness::exact;

        struct bounds
        {
            I lower, upper;
        };
        using param_type = bounds;
        constexpr param_type param() const { return {.lower = lower(), .upper = upper()}; }

        constexpr discrete_uniform(bounds b) : low_(b.lower), high_(b.upper)
        {
            if (high_ < low_)
                throw std::domain_error("wsl::probability::laws::discrete_uniform : il faut lower <= upper");
        }

        constexpr I lower() const noexcept { return low_; }
        constexpr I upper() const noexcept { return high_; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr sets::interval<I> support(Mode...) const noexcept { return {low_, high_}; }

        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double mean(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return ((detail::rational(low_) + detail::rational(high_)) / detail::rational(2.0)).template rounded<double>();
            double const a = static_cast<double>(low_), b = static_cast<double>(high_);
            return detail::is_finite(a + b) ? (a + b) * 0.5 : detail::sd::unfused_mul(a, 0.5) + detail::sd::unfused_mul(b, 0.5);
        }
        // Médiane inférieure (pour un nombre pair de valeurs, toute valeur entre
        // les deux du milieu en est une).
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr I median(Mode...) const noexcept { return static_cast<I>(low_ + static_cast<I>(span() / 2)); }
        // (n² − 1)/12, n = high − low + 1, en double-double.
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double variance(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return [&] { auto const n = detail::rational(high_) - detail::rational(low_) + detail::rational(1.0); return ((n * n - detail::rational(1.0)) / detail::rational(12.0)).template rounded<double>(); }();
            namespace sd = detail::sd;
            auto const [n, n_lo] = count();
            if (n > 0x1p500)
                return sd::unfused_mul(n, n) / 12.0;                                // impossible ici : n <= 2^64
            auto const [s, s_error] = sd::two_product(n, n);
            auto const [t, t_error] = sd::two_sum(s, -1.0);
            return detail::divide(t, (t_error + s_error) + sd::unfused_mul(2.0, sd::unfused_mul(n, n_lo)), 12.0, 0.0);
        }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double skewness(Mode...) const noexcept { return low_ == high_ ? std::numeric_limits<double>::quiet_NaN() : 0.0; }   // a = b : loi dégénérée, 0/0
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double entropy(Mode...) const noexcept
        {
            auto const [n, n_lo] = count();
            return detail::log_dd(n, n_lo);
        }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double pmf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < X.low_ || k > X.high_)
                return 0;
            auto const [n, n_lo] = X.count();
            return detail::divide(1.0, 0.0, n, n_lo);
        }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double log_pmf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < X.low_ || k > X.high_)
                return -std::numeric_limits<double>::infinity();
            return -X.entropy();
        }
        // P(X <= k) = (k − low + 1)/n.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double cdf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < X.low_)
                return 0;
            if (k >= X.high_)
                return 1;
            auto const [m, m_lo] = split(static_cast<std::uint64_t>(X.offset(k)) + 1);
            auto const [n, n_lo] = X.count();
            return detail::divide(m, m_lo, n, n_lo);
        }
        // P(X > k) = (high − k)/n.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double ccdf(I k, Mode...) const noexcept
        {
            auto const& X = *this;
            if (k < X.low_)
                return 1;
            if (k >= X.high_)
                return 0;
            auto const [m, m_lo] = split(X.span() - static_cast<std::uint64_t>(X.offset(k)));
            auto const [n, n_lo] = X.count();
            return detail::divide(m, m_lo, n, n_lo);
        }
        // Quantile exact : plus petit k tel que P(X <= k) >= p, pour la vraie loi,
        // soit low + ⌈p n⌉ − 1 (p = m 2^e, produit entier m n sur 128 bits). La cdf
        // calculée étant arrondie, wsl::probability::quantile(wsl::probability::cdf(k)) vaut k, ou k + 1 quand wsl::probability::cdf(k)
        // a été arrondie vers le haut. (« Le plus petit k dont la cdf calculée
        // atteint p » ne serait pas tenable : au-delà de 2^53 valeurs, des milliers
        // de k voisins ont la même cdf arrondie.)
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr I quantile(double p, Mode...) const
        {
            auto const& X = *this;
            if (!(p >= 0 && p <= 1))
                throw std::domain_error("wsl::probability::quantile : p doit être dans [0, 1]");
            if (p == 0)
                return X.low_;
            if (p == 1)
                return X.high_;
            std::uint64_t const b = std::bit_cast<std::uint64_t>(p);
            auto const biased = static_cast<int>(b >> 52);
            std::uint64_t const m = biased == 0 ? (b & 0x000fffffffffffff) : ((b & 0x000fffffffffffff) | 0x0010000000000000);
            int const e = biased == 0 ? -1074 : biased - 1075;               // p = m 2^e, e < 0
            detail::uint128 const n = detail::uint128{X.span()} + 1;
            detail::uint128 const product = detail::uint128{m} * n;          // < 2^117
            int const s = -e;
            detail::uint128 const whole = s >= 128 ? 0 : product >> s;
            bool const exact = s >= 128 ? product == 0 : (product & ((detail::uint128{1} << s) - 1)) == 0;
            detail::uint128 const ceiling = whole + (exact ? 0 : 1);         // ⌈p n⌉ >= 1
            using U = std::make_unsigned_t<I>;
            return static_cast<I>(static_cast<U>(static_cast<U>(X.low_) + static_cast<U>(static_cast<std::uint64_t>(ceiling - 1))));
        }

        template <std::uniform_random_bit_generator G>
        constexpr I sample(G& g) const
        {
            auto const& X = *this;
            return random::uniform_int(X.low_, X.high_, g);
        }

        friend constexpr bool operator==(discrete_uniform const&, discrete_uniform const&) = default;

    private:
        using U = std::make_unsigned_t<I>;
        constexpr std::uint64_t span() const noexcept                       // high − low, sans débordement
        {
            return static_cast<std::uint64_t>(static_cast<U>(static_cast<U>(high_) - static_cast<U>(low_)));
        }
        constexpr std::uint64_t offset(I k) const noexcept
        {
            return static_cast<std::uint64_t>(static_cast<U>(static_cast<U>(k) - static_cast<U>(low_)));
        }
        struct exact_double
        {
            double hi, lo;
        };
        // Entier de 64 bits en double-double exact : exact en double sous 2^53 ;
        // au-delà, les 53 bits de tête (11 bits nuls en queue) et le reste.
        static constexpr exact_double split(std::uint64_t v) noexcept
        {
            if (v < (std::uint64_t{1} << 53))
                return {static_cast<double>(v), 0.0};
            return {static_cast<double>(v & ~std::uint64_t{0x7ff}), static_cast<double>(v & 0x7ff)};
        }
        // n = high − low + 1, jusqu'à 2^64.
        constexpr exact_double count() const noexcept
        {
            if (span() == ~std::uint64_t{0})
                return {0x1p64, 0.0};
            return split(span() + 1);
        }

        I low_, high_;
    };

    // -----------------------------------------------------------------------
    // Bernoulli : vrai avec probabilité p. Tirage exact.
    // -----------------------------------------------------------------------
    template <law_number RealType = double>
    class bernoulli : public law_interface
    {
    public:
        using value_type = bool;
        static constexpr exactness sampling = exactness::exact;

        struct probability
        {
            double p;
        };
        using param_type = probability;
        constexpr param_type param() const { return {.p = p()}; }

        constexpr bernoulli(probability parameter) : p_(parameter.p)
        {
            if (!(p_ >= 0 && p_ <= 1))
                throw std::domain_error("wsl::probability::laws::bernoulli : p doit être dans [0, 1]");
        }

        constexpr double p() const noexcept { return p_; }
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr sets::interval<bool> support(Mode...) const noexcept { return {p_ == 1, p_ != 0}; }

        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double mean(Mode...) const noexcept { return p_; }
        // p (1 − p) = p − p², en double-double.
        template <class... Mode>
            requires mode_set<Mode...>
        constexpr double variance(Mode...) const noexcept
        {
            if constexpr (detail::exact_requested_v<Mode...>)
                return (detail::rational(p_) * (detail::rational(1.0) - detail::rational(p_))).template rounded<double>();
            namespace sd = detail::sd;
            if (p_ < 0x1p-480)                                               // p² sous le demi-ulp de p, et
                return p_;                                                   // produit exact loin des sous-normaux
            auto const [s, s_error] = sd::two_product(p_, p_);
            auto const [d, d_error] = sd::two_sum(p_, -s);
            return d + (d_error - s_error);
        }
        // −p log p − (1 − p) log(1 − p), log(1 − p) par log1p.
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double entropy(Mode...) const noexcept
        {
            if (p_ == 0 || p_ == 1)
                return 0;
            namespace sp = wsl::random::detail::pm;
            return -(detail::sd::unfused_mul(p_, sp::log(p_)) + detail::sd::unfused_mul(1.0 - p_, sp::log1p(-p_)));
        }

        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double pmf(bool k, Mode...) const noexcept { auto const& X = *this; return k ? X.p_ : 1.0 - X.p_; }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double cdf(bool k, Mode...) const noexcept { auto const& X = *this; return k ? 1.0 : 1.0 - X.p_; }
        template <class... Mode>
            requires approximate_allowed<Mode...>
        constexpr double ccdf(bool k, Mode...) const noexcept { auto const& X = *this; return k ? 0.0 : X.p_; }

        template <std::uniform_random_bit_generator G>
        constexpr bool sample(G& g) const
        {
            auto const& X = *this;
            return random::bernoulli_trial(X.p_, g);
        }

        friend constexpr bool operator==(bernoulli const&, bernoulli const&) = default;

    private:
        double p_;
    };

    // -----------------------------------------------------------------------
    // Lois sur les nombres rigoureux (décisions 67, 68 et 77 ; #109) : rational ou real. Fonctions
    // exactes, résultat par clôture (detail/rigorous.hpp) ; pas encore de tirage (#111).
    // -----------------------------------------------------------------------
    namespace rg = detail::rigorous;

    // Uniforme continue sur [a, b) : densité 1/(b − a).
    template <rg::rigorous_real P>
    class uniform<P> : public law_interface
    {
    public:
        using real_type = P;
        using value_type = rg::real_t<P>;
        static constexpr exactness sampling = exactness::exact;

        struct bounds
        {
            P lower = 0, upper = 1;
        };
        using param_type = bounds;
        param_type param() const { return {.lower = low_, .upper = high_}; }

        uniform() : uniform(bounds{}) {}
        uniform(bounds b) : low_(b.lower), high_(b.upper)
        {
            if (!rg::decided(low_ < high_))
                throw std::domain_error("wsl::probability::laws::uniform : il faut lower < upper");
        }

        P lower() const { return low_; }
        P upper() const { return high_; }
        sets::interval<value_type> support() const { return {value_type(low_), value_type(high_)}; }

        P mean() const { return (low_ + high_) / 2; }
        P median() const { return mean(); }
        P variance() const { return (high_ - low_) * (high_ - low_) / 12; }
        P skewness() const { return P(0); }
        P excess_kurtosis() const { return P(-6) / 5; }
        value_type entropy() const { return log(value_type(high_ - low_)); }

        template <rg::exact_argument X>
        rg::closure_t<P, X> pdf(X const& x) const
        {
            using R = rg::closure_t<P, X>;
            return inside(x) ? R(P(1) / (high_ - low_)) : R(0);
        }
        template <rg::exact_argument X>
        value_type log_pdf(X const& x) const
        {
            if (!inside(x))
                throw std::domain_error("wsl::probability::laws::uniform : log_pdf hors du support");
            return -log(value_type(high_ - low_));
        }
        template <rg::exact_argument X>
        rg::closure_t<P, X> cdf(X const& x) const
        {
            using R = rg::closure_t<P, X>;
            if (rg::decided(R(x) <= R(low_)))
                return R(0);
            if (rg::decided(R(high_) <= R(x)))
                return R(1);
            return (R(x) - R(low_)) / R(high_ - low_);
        }
        template <rg::exact_argument X>
        rg::closure_t<P, X> ccdf(X const& x) const
        {
            return rg::closure_t<P, X>(1) - cdf(x);
        }
        template <rg::exact_argument X>
        rg::closure_t<P, X> quantile(X const& p) const
        {
            using R = rg::closure_t<P, X>;
            rg::check_open_probability(R(p), "uniform");
            return R(low_) + R(p) * R(high_ - low_);
        }
        template <rg::exact_argument X>
        rg::closure_t<P, X> cquantile(X const& q) const
        {
            using R = rg::closure_t<P, X>;
            rg::check_open_probability(R(q), "uniform");
            return quantile(R(1) - R(q));
        }
        template <class G>
        value_type sample(G& g) const
        {
            return value_type(low_) + value_type(high_ - low_) * rg::uniform_of(g);   // a + (b − a) U
        }

        friend bool operator==(uniform const& a, uniform const& b) { return rg::decided(a.low_ == b.low_) && rg::decided(a.high_ == b.high_); }

    private:
        template <class X>
        bool inside(X const& x) const
        {
            using R = rg::closure_t<P, X>;
            return rg::decided(R(low_) <= R(x)) && rg::decided(R(x) < R(high_));
        }
        P low_, high_;
    };

    // Uniforme discrète sur {lower, …, upper} : masse 1/n.
    template <rg::rigorous_real P, law_integer I>
    class discrete_uniform<P, I> : public law_interface
    {
    public:
        using real_type = P;
        using value_type = I;
        static constexpr exactness sampling = exactness::exact;

        struct bounds
        {
            I lower, upper;
        };
        using param_type = bounds;
        param_type param() const { return {.lower = low_, .upper = high_}; }

        discrete_uniform(bounds b) : low_(b.lower), high_(b.upper)
        {
            if (high_ < low_)
                throw std::domain_error("wsl::probability::laws::discrete_uniform : il faut lower <= upper");
        }

        sets::interval<I> support() const { return {low_, high_}; }
        P count() const { return P(rg::integer_t<P>(high_) - rg::integer_t<P>(low_) + 1); }
        P mean() const { return (P(low_) + P(high_)) / 2; }
        P median() const { return mean(); }
        P variance() const { return (count() * count() - 1) / 12; }
        rg::real_t<P> entropy() const { return log(rg::real_t<P>(count())); }

        P pmf(I k) const { return k < low_ || high_ < k ? P(0) : P(1) / count(); }
        rg::real_t<P> log_pmf(I k) const
        {
            if (k < low_ || high_ < k)
                throw std::domain_error("wsl::probability::laws::discrete_uniform : log_pmf hors du support");
            return -log(rg::real_t<P>(count()));
        }
        P cdf(I k) const { return k < low_ ? P(0) : high_ <= k ? P(1) : P(rg::integer_t<P>(k) - rg::integer_t<P>(low_) + 1) / count(); }
        P ccdf(I k) const { return P(1) - cdf(k); }
        template <rg::exact_argument X>
        I quantile(X const& p) const
        {
            rg::check_open_probability(rg::closure_t<P, X>(p), "discrete_uniform");
            return rg::discrete_quantile(
                [&](I k) { return rg::closure_t<P, X>(cdf(k)); }, low_, high_, rg::closure_t<P, X>(p));
        }
        template <class G>
        I sample(G& g) const
        {
            auto const U = rg::uniform_of(g);                                // inversion
            return rg::discrete_quantile([&](I k) { return rg::real_t<P>(cdf(k)); }, low_, high_, U);
        }

        friend bool operator==(discrete_uniform const&, discrete_uniform const&) = default;

    private:
        I low_, high_;
    };

    // Bernoulli : vrai avec probabilité p.
    template <rg::rigorous_real P>
    class bernoulli<P> : public law_interface
    {
    public:
        using real_type = P;
        using value_type = bool;
        static constexpr exactness sampling = exactness::exact;

        struct probability
        {
            P p;
        };
        using param_type = probability;
        param_type param() const { return {.p = p_}; }

        bernoulli(probability parameter) : p_(parameter.p)
        {
            rg::check_probability(p_, "wsl::probability::laws::bernoulli : p doit être dans [0, 1]");
        }

        P p() const { return p_; }
        sets::interval<bool> support() const { return {rg::decided(p_ == P(1)), !rg::decided(p_ == P(0))}; }
        P mean() const { return p_; }
        P variance() const { return p_ * (P(1) - p_); }
        rg::real_t<P> entropy() const
        {
            using R = rg::real_t<P>;
            if (rg::decided(p_ == P(0)) || rg::decided(p_ == P(1)))
                return R(0);
            return -(R(p_) * log(R(p_)) + R(P(1) - p_) * log(R(P(1) - p_)));
        }
        P pmf(bool k) const { return k ? p_ : P(1) - p_; }
        rg::real_t<P> log_pmf(bool k) const
        {
            if (rg::decided(pmf(k) == P(0)))
                throw std::domain_error("wsl::probability::laws::bernoulli : log_pmf hors du support");
            return log(rg::real_t<P>(pmf(k)));
        }
        P cdf(bool k) const { return k ? P(1) : P(1) - p_; }
        P ccdf(bool k) const { return k ? P(0) : p_; }
        template <rg::exact_argument X>
        bool quantile(X const& u) const
        {
            using R = rg::closure_t<P, X>;
            rg::check_open_probability(R(u), "bernoulli");
            return !rg::decided(R(u) <= R(P(1) - p_));
        }
        template <class G>
        bool sample(G& g) const
        {
            return rg::decided(rg::uniform_of(g) < rg::real_t<P>(p_));
        }

        friend bool operator==(bernoulli const& a, bernoulli const& b) { return rg::decided(a.p_ == b.p_); }

    private:
        P p_;
    };
}
