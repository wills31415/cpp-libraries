#pragma once

#include <wsl/modes.hpp>

// Socle de elementary_functions et special_functions : conditions de la reproductibilité, et
// opérations flottantes élémentaires dont le résultat est imposé par IEEE 754.
//
// Toute fonction de elementary_functions et special_functions est écrite avec les seules opérations + − × ÷
// (et sqrt, fma explicites), dont la norme IEEE 754 impose l'arrondi correct. Garantie
// (design/interfaces.md, décision 51) : à build égal, mêmes bits ; d'une plateforme à l'autre,
// même résultat à la borne d'erreur près ; mêmes bits partout pour une fonction correctement
// arrondie. Deux choses la rendraient fausse, et sont refusées à la compilation :
//
//   - les optimisations « rapides » (-ffast-math) ;
//   - le calcul en précision étendue (x87).
//
// La contraction de a*b + c en une fma, que le compilateur a le droit de faire, est permise :
// les bornes d'erreur, établies opération par opération, restent valables avec un arrondi de
// moins. Seul un produit dont l'algorithme exige la valeur arrondie passe par unfused_mul.
//
// Le mode d'arrondi est supposé être celui par défaut (au plus proche, pair).

#include <bit>
#include <cfloat>
#include <cstdint>
#include <limits>
#include <type_traits>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "wsl::floating_point_arithmetic : -ffast-math (ou -ffinite-math-only) rend la garantie de reproductibilité impossible"
#endif

#if !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0
#error "wsl::floating_point_arithmetic : le calcul flottant doit se faire dans le type des opérandes (FLT_EVAL_METHOD == 0)"
#endif

#if !defined(__GNUC__)
#error "wsl::floating_point_arithmetic : seuls GCC et Clang sont pris en charge (barrière de contraction en assembleur)"
#endif

static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<float>::is_iec559,
              "wsl::floating_point_arithmetic : float et double doivent être les formats binary32 et binary64 d'IEEE 754");

namespace wsl::floating_point_arithmetic::detail
{
    // Rend la valeur opaque pour l'optimiseur : rien ne peut être fusionné à
    // travers. Sans effet en évaluation constante, qui ne fusionne jamais.
    template <class T>
    constexpr T opaque(T value) noexcept
    {
        if (!std::is_constant_evaluated())
        {
#if defined(__x86_64__)
            asm("" : "+x"(value));
#elif defined(__aarch64__)
            asm("" : "+w"(value));
#else
            asm("" : "+m"(value));
#endif
        }
        return value;
    }

    // Barrière de justesse contre la fusion en fma (design/interfaces.md, décisions 38 et 51) :
    // le produit doit être arrondi exactement une fois, parce que l'algorithme s'appuie sur sa
    // valeur arrondie (découpage de Veltkamp, produit d'une transformation sans erreur, astuce
    // d'arrondi par addition, identité exacte comme a*a − b*b pour a == b).
    template <class T>
    constexpr T unfused_mul(T a, T b) noexcept
    {
        return opaque(a * b);
    }

    // Somme et erreur exactes : a + b == sum + error exactement (Knuth).
    struct sum_error
    {
        double sum, error;
    };

    constexpr sum_error two_sum(double a, double b) noexcept
    {
        double const sum = a + b;
        double const b_virtual = sum - a;
        double const a_virtual = sum - b_virtual;
        return {sum, (a - a_virtual) + (b - b_virtual)};
    }

    // Découpage de Veltkamp : x == high + low exactement, high sur 26 bits
    // significatifs et low sur 27, si bien que les produits de deux moitiés sont
    // exacts.
    struct halves
    {
        double high, low;
    };

    constexpr halves split(double x) noexcept
    {
        double const t = unfused_mul(x, 0x1.0000002p27);   // 2^27 + 1
        double const high = t - (t - x);
        return {high, x - high};
    }

    // Produit et erreur exacts : a · b == product + error exactement.
    //
    // Avec une fma matérielle (ARM64 ; x86-64 compilé avec -mfma, -march=haswell
    // ou x86-64-v3…), l'erreur est fma(a, b, −product) : 2 opérations. Sinon, et en
    // évaluation constante, le produit de Dekker : 17 opérations. L'erreur d'un
    // produit étant unique, les deux rendent les mêmes bits — tant que Dekker est
    // exact : facteurs sous 2^995 (le découpage multiplie par 2^27 + 1) et
    // exposants de a et b de somme >= −970 (pas de produit partiel sous-normal).
    // Chaque appel doit le garantir ; les tests de précision de l'exact, comparés au bit
    // près sur des cibles avec et sans fma, le vérifient.
    //
    // WSL_SPECIAL_NO_FMA force Dekker partout.
#if (defined(__FMA__) || defined(__FP_FAST_FMA) || defined(__aarch64__)) && !defined(WSL_SPECIAL_NO_FMA)
    inline constexpr bool hardware_fma = true;
#else
    inline constexpr bool hardware_fma = false;
#endif

    constexpr sum_error two_product(double a, double b) noexcept
    {
        double const product = unfused_mul(a, b);
        if constexpr (hardware_fma)
        {
            if (!std::is_constant_evaluated())
                return {product, __builtin_fma(a, b, -product)};
        }
        auto const [a_high, a_low] = split(a);
        auto const [b_high, b_low] = split(b);
        double const error = (((unfused_mul(a_high, b_high) - product) + unfused_mul(a_high, b_low)) + unfused_mul(a_low, b_high))
                           + unfused_mul(a_low, b_low);
        return {product, error};
    }

    // Entier non signé de 128 bits (extension de GCC et Clang, d'où __extension__
    // sous -Wpedantic) : réduction de Payne–Hanek, en arithmétique entière exacte.
    __extension__ typedef unsigned __int128 uint128;

    // Somme exacte quand |a| >= |b| (ou a = 0) : trois opérations (Dekker).
    constexpr sum_error fast_two_sum(double a, double b) noexcept
    {
        double const sum = a + b;
        return {sum, (a - sum) + b};
    }

    // Valeur en double-double : hi + lo, |lo| bien plus petit que |hi|.
    struct double_double
    {
        double hi, lo;
    };

    constexpr std::uint64_t bits(double x) noexcept { return std::bit_cast<std::uint64_t>(x); }
    constexpr double from_bits(std::uint64_t b) noexcept { return std::bit_cast<double>(b); }

    // 2^e, pour e dans [-1022, 1023] (exposant d'un double normal).
    constexpr double power_of_two(int e) noexcept
    {
        return from_bits(static_cast<std::uint64_t>(e + 1023) << 52);
    }

    // Exposant e de x > 0 fini : 2^e <= x < 2^(e+1), sous-normaux compris.
    constexpr int exponent_of(double x) noexcept
    {
        std::uint64_t const b = bits(x);
        if ((b >> 52) == 0)
            return (63 - std::countl_zero(b)) - 1074;
        return static_cast<int>(b >> 52) - 1023;
    }

    // x · 2^n, n quelconque, en plusieurs étapes si n sort de [−1022, 1023]. Les
    // étapes de montée sont exactes jusqu'au débordement éventuel (alors ±∞, voulu) ;
    // en descente, chaque étape intermédiaire reste normale tant que le résultat
    // n'est pas minuscule, si bien qu'il n'y a qu'un arrondi, celui de la dernière,
    // si le résultat est sous-normal.
    constexpr double scale_by_power_of_two(double x, int n) noexcept
    {
        while (n > 1023)
        {
            x = unfused_mul(x, power_of_two(1023));
            n -= 1023;
        }
        while (n < -1022)
        {
            x = unfused_mul(x, power_of_two(-1022));
            n += 1022;
        }
        return unfused_mul(x, power_of_two(n));
    }

    inline constexpr double infinity_v = std::numeric_limits<double>::infinity();
    inline constexpr double quiet_nan = std::numeric_limits<double>::quiet_NaN();

    // Racine carrée correctement arrondie, en arithmétique entière : sert à l'évaluation
    // constante, où l'instruction matérielle n'est pas disponible. Même résultat qu'elle,
    // puisque l'arrondi correct est unique.
    constexpr double sqrt_by_integers(double x) noexcept     // x > 0 fini
    {
        std::uint64_t const b = bits(x);
        int exponent = static_cast<int>(b >> 52);
        std::uint64_t mantissa = b & 0x000fffffffffffff;
        if (exponent == 0)                                          // sous-normal : normaliser
        {
            int const shift = std::countl_zero(mantissa) - 11;
            mantissa <<= shift;
            exponent = 1 - shift;
        }
        mantissa |= 0x0010000000000000;
        int e = exponent - 1075;                                    // x = m · 2^e, m sur 53 bits
        uint128 m = mantissa;
        if (e & 1)                                                  // exposant pair
        {
            m <<= 1;
            --e;
        }
        // n = m · 2^54 dans [2^106, 2^108) : sa racine entière R a 54 bits, un de plus que le
        // résultat, pour l'arrondi.
        uint128 const n = m << 54;
        uint128 root = 0, remainder = 0;
        for (int i = 106; i >= 0; i -= 2)                           // racine chiffre par chiffre
        {
            remainder = (remainder << 2) | ((n >> i) & 3);
            uint128 const trial = (root << 2) | 1;
            root <<= 1;
            if (remainder >= trial)
            {
                remainder -= trial;
                root |= 1;
            }
        }
        // Arrondi au plus proche sur le bit de plus. Égalité impossible : une racine de double
        // n'est jamais à mi-chemin de deux doubles.
        std::uint64_t result = static_cast<std::uint64_t>(root >> 1) + static_cast<std::uint64_t>(root & 1);
        int result_exponent = (e - 54) / 2 + 1;                     // √(n 2^(e−54)) = R 2^((e−54)/2)
        if (result >> 53)
        {
            result >>= 1;
            ++result_exponent;
        }
        return static_cast<double>(result) * power_of_two(result_exponent);
    }

    // Racine carrée correctement arrondie (IEEE 754), évaluable à la compilation.
    constexpr double sqrt(double x) noexcept
    {
        if (!std::is_constant_evaluated())
            return __builtin_sqrt(x);                                   // IEEE 754 : arrondi correct
        if (!(x == x) || x == 0 || x == infinity_v)
            return x;
        if (x < 0)
            return quiet_nan;
        return sqrt_by_integers(x);
    }

    // Surcharges supplémentaires à la manière de <cmath> : arguments arithmétiques mêlés
    // (entiers, float, double), calculés en double ; tous float ou tous double : les
    // surcharges propres ; long double exclu (voir les suppressions).
    template <class... A>
    concept mixed_arithmetic = (std::is_arithmetic_v<A> && ...) && (!std::is_same_v<A, long double> && ...)
                               && !(std::is_same_v<A, float> && ...) && !(std::is_same_v<A, double> && ...);
}
