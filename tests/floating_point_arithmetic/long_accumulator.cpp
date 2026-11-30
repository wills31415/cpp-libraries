// Accumulateur long (design/interfaces.md, décision 52) : somme exacte de doubles et de
// produits, arrondie une fois. Références indépendantes : entiers de 128 bits (somme exacte
// d'entiers mis à une échelle commune, puis conversion correctement arrondie), cas limites
// IEEE, indépendance de l'ordre, évaluation constante.
#include <wsl/floating_point_arithmetic/detail/long_accumulator.hpp>

#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <random>
#include <vector>

namespace
{
    __extension__ typedef __int128 int128;
    using wsl::floating_point_arithmetic::detail::long_accumulator;

    template <class T = double, class... X>
    constexpr T exact_sum(X... x)
    {
        long_accumulator s;
        (s.add(x), ...);
        return s.template rounded<T>();
    }

    bool same(double a, double b) { return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b); }

    // Entiers signés de 60 bits au plus mis à l'échelle 2^e : la somme exacte tient dans un
    // entier de 128 bits, et sa conversion en double est correctement arrondie.
    void against_integers()
    {
        std::mt19937_64 g(52);
        for (int c = 0; c < 20000; ++c)
        {
            int const n = 1 + static_cast<int>(g() % 40);
            int const e = static_cast<int>(g() % 200) - 100;
            int128 total = 0;
            long_accumulator s;
            for (int k = 0; k < n; ++k)
            {
                std::int64_t const v = static_cast<std::int64_t>(g() >> (4 + g() % 50)) * ((g() & 1) ? 1 : -1);
                // v · 2^e est un double exact si |v| < 2^53 ; sinon, on l'arrondit d'abord
                double const x = std::ldexp(static_cast<double>(v), e);
                total += static_cast<int128>(static_cast<double>(v));
                s.add(x);
            }
            double const want = std::ldexp(static_cast<double>(total), e);
            assert(same(s.rounded(), want == 0 ? 0.0 : want));
        }
    }

    // Produits : a·b pour a, b entiers de 26 bits au plus, exacts en double.
    void products()
    {
        std::mt19937_64 g(7);
        for (int c = 0; c < 20000; ++c)
        {
            int128 total = 0;
            long_accumulator s;
            for (int k = 0; k < 16; ++k)
            {
                auto const a = static_cast<std::int64_t>(g() % (1 << 26)) - (1 << 25);
                auto const b = static_cast<std::int64_t>(g() % (1 << 26)) - (1 << 25);
                total += static_cast<int128>(a) * b;
                s.add_product(std::ldexp(double(a), -40), std::ldexp(double(b), 30));
            }
            assert(same(s.rounded(), std::ldexp(static_cast<double>(total), -10)));
        }
        // Un produit qui déborde en double, compensé : exact.
        long_accumulator s;
        s.add_product(0x1p1000, 0x1p1000);
        s.add_product(-0x1p1000, 0x1p1000);
        s.add(3.0);
        assert(s.rounded() == 3.0);
        // Un produit sous le plus petit sous-normal, rendu visible par aucun autre terme : 0.
        long_accumulator u;
        u.add_product(0x1p-1074, 0x1p-1074);
        assert(u.rounded() == 0 && !std::signbit(u.rounded()));
    }

    void special_values()
    {
        double const inf = std::numeric_limits<double>::infinity();
        assert(exact_sum(1e308, 1.0, -1e308) == 1.0);                        // annulation
        assert(exact_sum(0x1p-1074, 0x1p-1074) == 0x1p-1073);                 // sous-normaux
        assert(exact_sum(1.0, 0x1p-53) == 1.0 && exact_sum(1.0, 0x1p-53, 0x1p-200) == 1.0 + 0x1p-52);   // pair, puis collant
        assert(exact_sum(0x1.fffffffffffffp1023, 0x1p970) == inf);           // dépassement par arrondi
        assert(exact_sum(0x1.fffffffffffffp1023, 0x1p969) == 0x1.fffffffffffffp1023);   // sous le milieu
        assert(std::isnan(exact_sum(inf, -inf)) && exact_sum(inf, 1.0, -1e308) == inf);
        assert(std::isnan(exact_sum(std::numeric_limits<double>::quiet_NaN(), 1.0)));
        assert(std::signbit(exact_sum(-0.0, -0.0)) && !std::signbit(exact_sum(-0.0, 0.0)) && !std::signbit(exact_sum(1.0, -1.0)));
        assert(!std::signbit(long_accumulator{}.rounded()));
        long_accumulator p;
        p.add_product(inf, 0.0);
        assert(std::isnan(p.rounded()));
        // Vers float : un seul arrondi (pas de double arrondi par le double).
        assert(exact_sum<float>(1.0, 0x1p-24, 0x1p-60) == 1.0f + 0x1p-23f);
        assert(exact_sum<float>(0x1p-149, 0x1p-151) == 0x1p-149f && exact_sum<float>(3e38, 3e38) == std::numeric_limits<float>::infinity());
    }

    // Le résultat ne dépend pas de l'ordre, ni d'un découpage en accumulateurs fusionnés.
    void order_independent()
    {
        std::mt19937_64 g(11);
        std::uniform_real_distribution<double> u(-1, 1);
        for (int c = 0; c < 500; ++c)
        {
            std::vector<double> x(1 + g() % 300);
            for (double& v : x)
                v = std::ldexp(u(g), static_cast<int>(g() % 120) - 60);
            long_accumulator forward, backward, left, right;
            for (double v : x)
                forward.add(v);
            for (auto it = x.rbegin(); it != x.rend(); ++it)
                backward.add(*it);
            for (std::size_t k = 0; k < x.size(); ++k)
                (k % 3 == 0 ? left : right).add(x[k]);
            left.add(right);
            assert(same(forward.rounded(), backward.rounded()) && same(forward.rounded(), left.rounded()));
        }
    }

    // Le grand accumulateur rend les mêmes bits que le petit, cases versées en cours de route
    // comprises (plus de 2^11 termes de même exposant), valeurs spéciales et zéros signés.
    void large_matches_small()
    {
        using wsl::floating_point_arithmetic::detail::large_long_accumulator;
        std::mt19937_64 g(71);
        std::uniform_real_distribution<double> u(-1, 1);
        for (int c = 0; c < 40; ++c)
        {
            std::size_t const n = 1 + g() % 20000;
            long_accumulator small;
            auto* large = new large_long_accumulator;
            for (std::size_t k = 0; k < n; ++k)
            {
                double x = std::ldexp(u(g), static_cast<int>(g() % (c % 2 == 0 ? 4 : 2000)) - (c % 2 == 0 ? 2 : 1050));
                if (g() % 997 == 0)
                    x = std::bit_cast<double>(g() & 0x800fffffffffffff);    // sous-normal ou zéro signé
                small.add(x);
                large->add(x);
            }
            assert(same(small.rounded(), large->rounded()) && std::bit_cast<std::uint32_t>(small.rounded<float>()) == std::bit_cast<std::uint32_t>(large->rounded<float>()));
            delete large;
        }
        // Produits : mêmes bits que le petit, près des bornes (voie entière) comme loin (two_product).
        for (int c = 0; c < 40; ++c)
        {
            long_accumulator small;
            auto* large = new large_long_accumulator;
            for (int k = 0; k < 5000; ++k)
            {
                int const span = c % 2 == 0 ? 40 : 1000;
                double const a = std::ldexp(u(g), static_cast<int>(g() % span) - span / 2);
                double const b = std::ldexp(u(g), static_cast<int>(g() % span) - span / 2);
                small.add_product(a, b);
                large->add_product(a, b);
            }
            assert(same(small.rounded(), large->rounded()));
            delete large;
        }
        auto* z = new large_long_accumulator;
        z->add(-0.0);
        assert(std::signbit(z->rounded()));
        z->add(std::numeric_limits<double>::infinity());
        assert(z->rounded() == std::numeric_limits<double>::infinity());
        delete z;
    }

    static_assert(exact_sum(1e308, 1.0, -1e308) == 1.0 && exact_sum(0.1, 0.2, -0.3) == 0x1p-55);
}

int main()
{
    against_integers();
    products();
    special_values();
    order_independent();
    large_matches_small();
    std::puts("floating_point_arithmetic.long_accumulator : OK");
}
