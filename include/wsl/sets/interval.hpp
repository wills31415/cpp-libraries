#pragma once

// wsl::sets::interval<T> : l'intervalle {x : a ≤ x ≤ b}, une partie de l'ensemble que T représente
// (design/interfaces.md, décision 76) : ℝ pour float, double et wsl::real (number_set_v, décision
// 59), ℤ pour les entiers, ℚ pour wsl::rational, T lui-même sinon (bool, matrices dans l'ordre
// produit). Le strict nécessaire pour les supports et les domaines, en attendant la bibliothèque des
// ensembles.
//
//   namespace sets = wsl::sets;
//   sets::interval<double> I(0, 1);                       // [0, 1]
//   sets::interval<double>(sets::open(0), 1);             // ]0, 1]
//   sets::interval<double>(0, wsl::infinity);             // [0, +∞[ : un côté infini est ouvert
//   sets::interval<int>(sets::open(0), 3);                // ]0, 3] = [1, 3] dans ℤ
//   sets::interval<bool>(false, true);                    // {faux, vrai}
//   I.contains(0.5);  I.subset_of(J);  I == J;  intersection(I, J);  convex_hull(I, J);
//   I + J;  2 * I + 1;  sets::increasing_image(I, f);     // images : le plus petit intervalle qui les contient
//
// a > b (ou a et b incomparables) : l'ensemble vide, comme {x : a ≤ x ≤ b}. Les bornes flottantes
// d'une somme ou d'une image affine sont arrondies vers l'extérieur.

#include <wsl/floating_point_arithmetic/rounding.hpp>
#include <wsl/number.hpp>

#include <concepts>
#include <format>
#include <limits>
#include <ranges>
#include <tuple>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <cstddef>

namespace wsl::sets
{
    // Une borne exclue : sets::open(a).
    template <class T>
    struct open_bound
    {
        T value;
    };
    template <class T>
    constexpr open_bound<T> open(T value)
    {
        return {std::move(value)};
    }

    namespace detail
    {
        // L'ordre de T : a ≤ b ; meet (le plus grand minorant) et join (le plus petit majorant).
        // Ordre de T s'il en a un (<=) ; sinon l'ordre produit, coordonnée par coordonnée : ℂ ≅ ℝ²
        // (partie réelle, partie imaginaire), tableaux et vecteurs, n-uplets. Spécialiser lattice<T>
        // pour un autre ordre (matrices : coefficient par coefficient).
        template <class T>
        struct lattice;

        template <class T>
        constexpr bool less_equal(T const& a, T const& b)
        {
            return lattice<T>::less_equal(a, b);
        }

        template <class T>
        concept complex_like = requires(T const& z) {
            z.real();
            z.imag();
            T(z.real(), z.imag());
        } && !std::is_arithmetic_v<T>;

        template <class T>
        concept tuple_like = requires { std::tuple_size<T>::value; } && !std::ranges::range<T>;

        template <class T>
        struct lattice
        {
            static constexpr bool less_equal(T const& a, T const& b)
            {
                if constexpr (complex_like<T>)
                    return detail::less_equal(a.real(), b.real()) && detail::less_equal(a.imag(), b.imag());
                else if constexpr (tuple_like<T>)
                    return [&]<std::size_t... k>(std::index_sequence<k...>) {
                        return (detail::less_equal(std::get<k>(a), std::get<k>(b)) && ...);
                    }(std::make_index_sequence<std::tuple_size_v<T>>{});
                else if constexpr (std::ranges::range<T>)
                {
                    // Tableaux (std::array, std::vector) : leur <= est lexicographique, pas l'ordre produit.
                    auto j = std::ranges::begin(b);
                    for (auto const& x : a)
                        if (!detail::less_equal(x, *j++))
                            return false;
                    return true;
                }
                else
                    return static_cast<bool>(a <= b);
            }
            static constexpr T meet(T const& a, T const& b) { return combine(a, b, false); }
            static constexpr T join(T const& a, T const& b) { return combine(a, b, true); }

        private:
            static constexpr T combine(T const& a, T const& b, bool upper)
            {
                if constexpr (complex_like<T>)
                    return T(lattice<decltype(a.real())>::combine_value(a.real(), b.real(), upper),
                             lattice<decltype(a.imag())>::combine_value(a.imag(), b.imag(), upper));
                else if constexpr (tuple_like<T>)
                    return [&]<std::size_t... k>(std::index_sequence<k...>) {
                        return T{lattice<std::tuple_element_t<k, T>>::combine_value(std::get<k>(a), std::get<k>(b), upper)...};
                    }(std::make_index_sequence<std::tuple_size_v<T>>{});
                else if constexpr (std::ranges::range<T>)
                {
                    T r = a;
                    auto j = std::ranges::begin(b);
                    for (auto& x : r)
                    {
                        x = lattice<std::remove_cvref_t<decltype(x)>>::combine_value(x, *j, upper);
                        ++j;
                    }
                    return r;
                }
                else
                    return less_equal(a, b) == upper ? b : a;
            }

        public:
            static constexpr T combine_value(T const& a, T const& b, bool upper) { return combine(a, b, upper); }
        };

        // Un ensemble discret, où une borne ouverte se ferme sur le voisin : ℤ, {faux, vrai}.
        template <class T>
        concept discrete = std::integral<T> || std::same_as<T, wsl::integer>;

        template <class T>
        constexpr bool infinite_value(T const& x)
        {
            if constexpr (std::floating_point<T>)
                return x == std::numeric_limits<T>::infinity() || x == -std::numeric_limits<T>::infinity();
            else
                return false;
        }

        template <class A>
        inline constexpr bool is_open_bound = false;
        template <class U>
        inline constexpr bool is_open_bound<open_bound<U>> = true;

        // Une borne lue par le constructeur : valeur, ouverte, infinie.
        template <class T>
        struct bound
        {
            T value{};
            bool open = false, infinite = false;
        };

        template <class T, class A>
        constexpr bound<T> read(A const& a, bool lower)
        {
            if constexpr (std::same_as<A, infinity_t> || std::same_as<A, negative_infinity_t>)
            {
                if ((std::same_as<A, infinity_t>) == lower)
                    throw std::domain_error("wsl::sets::interval : −∞ en borne supérieure, ou +∞ en borne inférieure");
                return {T{}, true, true};
            }
            else if constexpr (is_open_bound<A>)
            {
                bound<T> b = read<T>(static_cast<T>(a.value), lower);
                b.open = true;
                return b;
            }
            else
            {
                T const v = static_cast<T>(a);
                if constexpr (std::floating_point<T>)
                {
                    if (!(v == v))
                        throw std::domain_error("wsl::sets::interval : borne NaN");
                    if (infinite_value(v))
                    {
                        if ((v > 0) == lower)
                            throw std::domain_error("wsl::sets::interval : −∞ en borne supérieure, ou +∞ en borne inférieure");
                        return {T{}, true, true};
                    }
                }
                return {v, false, false};
            }
        }
    }

    template <class T>
    class interval
    {
        using order = detail::lattice<T>;   // less_equal, meet, join

    public:
        using value_type = T;

        // [a, b] ; chaque borne : une valeur (incluse), sets::open(a) (exclue), ±wsl::infinity.
        template <class A, class B>
        constexpr interval(A const& a, B const& b) : low_(detail::read<T>(a, true)), high_(detail::read<T>(b, false))
        {
            normalize();
        }
        // Le point {x}.
        constexpr explicit interval(T x) : interval(x, x) {}

        static constexpr interval empty()
        {
            interval I;
            I.empty_ = true;
            return I;
        }
        static constexpr interval entire() { return interval(-wsl::infinity, wsl::infinity); }

        constexpr bool is_empty() const noexcept { return empty_; }
        constexpr bool bounded_below() const noexcept { return !empty_ && !low_.infinite; }
        constexpr bool bounded_above() const noexcept { return !empty_ && !high_.infinite; }
        // Bornes : ±∞ pour un côté non borné (T flottant), std::domain_error sinon (et pour le vide).
        constexpr T lower() const { return value(low_, false); }
        constexpr T upper() const { return value(high_, true); }
        constexpr bool lower_is_open() const noexcept { return low_.open; }
        constexpr bool upper_is_open() const noexcept { return high_.open; }

        constexpr bool contains(T const& x) const
        {
            if (empty_)
                return false;
            bool const above = low_.infinite || (low_.open ? !order::less_equal(x, low_.value) : order::less_equal(low_.value, x));
            bool const below = high_.infinite || (high_.open ? !order::less_equal(high_.value, x) : order::less_equal(x, high_.value));
            return above && below;
        }
        constexpr bool subset_of(interval const& J) const
        {
            return empty_ || (!J.empty_ && !lower_side_before(low_, J.low_) && !upper_side_after(high_, J.high_));
        }
        friend constexpr bool operator==(interval const& I, interval const& J)
        {
            return I.empty_ == J.empty_ && (I.empty_ || (same(I.low_, J.low_) && same(I.high_, J.high_)));
        }

        friend constexpr interval intersection(interval const& I, interval const& J)
        {
            if (I.empty_ || J.empty_)
                return empty();
            interval R;
            R.low_ = lower_side_before(I.low_, J.low_) ? J.low_ : I.low_;
            R.high_ = upper_side_after(I.high_, J.high_) ? J.high_ : I.high_;
            R.normalize();
            return R;
        }
        // Le plus petit intervalle qui contient I et J.
        friend constexpr interval convex_hull(interval const& I, interval const& J)
        {
            if (I.empty_)
                return J;
            if (J.empty_)
                return I;
            interval R;
            R.low_ = lower_side_before(I.low_, J.low_) ? I.low_ : J.low_;
            R.high_ = upper_side_after(I.high_, J.high_) ? I.high_ : J.high_;
            return R;
        }

        // --- Images (supports des lois) : le plus petit intervalle qui contient l'image -----------

        // {x + y : x ∈ I, y ∈ J} (somme de Minkowski).
        friend constexpr interval operator+(interval const& I, interval const& J)
            requires requires(T const& a) { a + a; }
        {
            if (I.empty_ || J.empty_)
                return empty();
            interval R;
            R.low_ = combine(I.low_, J.low_, false);
            R.high_ = combine(I.high_, J.high_, true);
            return R;
        }
        // {x + c : x ∈ I} et {c · x : x ∈ I}.
        friend constexpr interval operator+(interval const& I, T const& c)
            requires requires(T const& a) { a + a; }
        {
            return I + interval(c);
        }
        friend constexpr interval operator+(T const& c, interval const& I)
            requires requires(T const& a) { a + a; }
        {
            return I + interval(c);
        }
        friend constexpr interval operator-(interval const& I)
            requires requires(T const& a) { -a; }
        {
            if (I.empty_)
                return I;
            interval R;
            R.low_ = negated(I.high_);
            R.high_ = negated(I.low_);
            return R;
        }
        friend constexpr interval operator-(interval const& I, T const& c)
            requires requires(T const& a) { a - a; }
        {
            return I + (-interval(c));
        }
        friend constexpr interval operator*(T const& c, interval const& I)
            requires requires(T const& a) { a * a; }
        {
            if (I.empty_)
                return I;
            if (c == T(0))
                return interval(T(0));
            if (c < T(0))
                return (-c) * (-I);
            interval R;
            R.low_ = scaled(I.low_, c, false);
            R.high_ = scaled(I.high_, c, true);
            return R;
        }
        friend constexpr interval operator*(interval const& I, T const& c)
            requires requires(T const& a) { a * a; }
        {
            return c * I;
        }

        // f croissante (décroissante) sur I : [f(a), f(b)] ([f(b), f(a)]), ouvertures gardées ; un côté
        // infini (T flottant) prend la limite f(±∞), non atteinte : ouvert. f est prise telle quelle.
        template <class Fn>
        friend constexpr interval increasing_image(interval const& I, Fn f)
        {
            return I.image(f, false);
        }
        template <class Fn>
        friend constexpr interval decreasing_image(interval const& I, Fn f)
        {
            return I.image(f, true);
        }

        // Notation française : [0, 1], ]0, 1], [0, +∞[, ∅.
        friend std::string to_string(interval const& I)
        {
            if (I.empty_)
                return "∅";
            auto text = [](detail::bound<T> const& b, bool upper) -> std::string {
                if (b.infinite)
                    return upper ? "+∞" : "−∞";
                if constexpr (std::same_as<T, bool>)
                    return b.value ? "true" : "false";
                else if constexpr (requires { std::format("{}", b.value); })
                    return std::format("{}", b.value);
                else
                    return to_string(b.value);
            };
            return std::string(I.low_.open ? "]" : "[") + text(I.low_, false) + ", " + text(I.high_, true) + (I.high_.open ? "[" : "]");
        }
        friend std::ostream& operator<<(std::ostream& os, interval const& I) { return os << to_string(I); }

    private:
        constexpr interval() = default;

        constexpr T value(detail::bound<T> const& b, bool upper) const
        {
            if (empty_)
                throw std::domain_error("wsl::sets::interval : borne de l'ensemble vide");
            if (b.infinite)
            {
                if constexpr (std::floating_point<T>)
                    return upper ? std::numeric_limits<T>::infinity() : -std::numeric_limits<T>::infinity();
                else
                    throw std::domain_error("wsl::sets::interval : côté non borné");
            }
            return b.value;
        }

        // Ouvertures fermées sur le voisin (ensemble discret), puis le vide.
        constexpr void normalize()
        {
            if constexpr (detail::discrete<T>)
            {
                if (!low_.infinite && low_.open)
                {
                    if constexpr (std::same_as<T, bool>)
                    {
                        if (low_.value)
                            empty_ = true;
                        low_ = {true, false, false};
                    }
                    else
                    {
                        if constexpr (std::integral<T>)
                            if (low_.value == std::numeric_limits<T>::max())
                                empty_ = true;
                        if (!empty_)
                            low_ = {T(low_.value + 1), false, false};
                    }
                }
                if (!high_.infinite && high_.open)
                {
                    if constexpr (std::same_as<T, bool>)
                    {
                        if (!high_.value)
                            empty_ = true;
                        high_ = {false, false, false};
                    }
                    else
                    {
                        if constexpr (std::integral<T>)
                            if (high_.value == std::numeric_limits<T>::min())
                                empty_ = true;
                        if (!empty_)
                            high_ = {T(high_.value - 1), false, false};
                    }
                }
            }
            if (empty_ || low_.infinite || high_.infinite)
                return;
            if (!order::less_equal(low_.value, high_.value))
                empty_ = true;
            else if ((low_.open || high_.open) && order::less_equal(high_.value, low_.value))
                empty_ = true;                                  // ]a, a], [a, a[, ]a, a[
        }

        static constexpr bool same(detail::bound<T> const& a, detail::bound<T> const& b)
        {
            if (a.infinite || b.infinite)
                return a.infinite == b.infinite;
            return a.open == b.open && order::less_equal(a.value, b.value) && order::less_equal(b.value, a.value);
        }
        // La borne inférieure a commence avant b (a laisse entrer des points que b exclut).
        static constexpr bool lower_side_before(detail::bound<T> const& a, detail::bound<T> const& b)
        {
            if (b.infinite)
                return false;
            if (a.infinite)
                return true;
            if (!order::less_equal(b.value, a.value))
                return true;                                    // a < b (ou incomparables)
            return order::less_equal(a.value, b.value) && !a.open && b.open;
        }
        static constexpr bool upper_side_after(detail::bound<T> const& a, detail::bound<T> const& b)
        {
            if (b.infinite)
                return false;
            if (a.infinite)
                return true;
            if (!order::less_equal(a.value, b.value))
                return true;
            return order::less_equal(b.value, a.value) && !a.open && b.open;
        }

        // Bornes d'une somme : infinie si l'une l'est, ouverte si l'une l'est, arrondie vers l'extérieur.
        static constexpr detail::bound<T> combine(detail::bound<T> const& a, detail::bound<T> const& b, bool upper)
        {
            if (a.infinite || b.infinite)
                return {T{}, true, true};
            detail::bound<T> r{T{}, a.open || b.open, false};
            if constexpr (std::floating_point<T>)
            {
                namespace fpa = floating_point_arithmetic;
                r.value = upper ? fpa::add(a.value, b.value, fpa::toward_positive) : fpa::add(a.value, b.value, fpa::toward_negative);
                if (detail::infinite_value(r.value))
                    return {T{}, true, true};
            }
            else
                r.value = a.value + b.value;
            return r;
        }
        static constexpr detail::bound<T> negated(detail::bound<T> const& a)
        {
            if (a.infinite)
                return a;
            return {T(-a.value), a.open, false};
        }
        static constexpr detail::bound<T> scaled(detail::bound<T> const& a, T const& c, bool upper)
        {
            if (a.infinite)
                return a;
            detail::bound<T> r{T{}, a.open, false};
            if constexpr (std::floating_point<T>)
            {
                namespace fpa = floating_point_arithmetic;
                r.value = upper ? fpa::multiply(c, a.value, fpa::toward_positive) : fpa::multiply(c, a.value, fpa::toward_negative);
                if (detail::infinite_value(r.value))
                    return {T{}, true, true};
            }
            else
                r.value = c * a.value;
            return r;
        }

        template <class Fn>
        constexpr interval image(Fn& f, bool decreasing) const
        {
            if (empty_)
                return *this;
            auto at = [&](detail::bound<T> const& b, bool upper) -> detail::bound<T> {
                if (b.infinite && !std::floating_point<T>)
                    throw std::domain_error("wsl::sets::interval : image d'un côté non borné");
                T const x = b.infinite ? value(b, upper) : b.value;
                T const y = static_cast<T>(f(x));
                if (detail::infinite_value(y))
                    return {T{}, true, true};
                return {y, b.open || b.infinite, false};
            };
            interval R;
            detail::bound<T> const a = at(low_, false), b = at(high_, true);
            R.low_ = decreasing ? b : a;
            R.high_ = decreasing ? a : b;
            R.normalize();
            return R;
        }

        detail::bound<T> low_{}, high_{};
        bool empty_ = false;
    };
}

template <class T>
struct std::formatter<wsl::sets::interval<T>> : std::formatter<std::string_view>
{
    auto format(wsl::sets::interval<T> const& I, std::format_context& context) const
    {
        return std::formatter<std::string_view>::format(to_string(I), context);
    }
};
