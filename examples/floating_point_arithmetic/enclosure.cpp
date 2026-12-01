// La théorie des flottants : une somme exacte qui échappe à l'arithmétique naïve, et un
// encadrement rigoureux d'un calcul par les arrondis dirigés, sans toucher au mode du processeur.

#include <wsl/floating_point_arithmetic>

#include <array>
#include <cstdio>

int main()
{
    namespace fpa = wsl::floating_point_arithmetic;

    // 1e16 + 1 − 1e16 : la somme naïve perd le 1 ; l'erreur de two_sum le retrouve.
    auto const [s, e] = fpa::two_sum(1e16, 1.0);
    double const naive = s - 1e16;
    double const exact = fpa::sum(std::array{1e16, 1.0, -1e16});

    // (1/3 + 1/7) × 3 encadré : chaque opération arrondie vers le bas, puis vers le haut.
    double const low = fpa::multiply(fpa::add(fpa::divide(1.0, 3.0, fpa::toward_negative),
                                              fpa::divide(1.0, 7.0, fpa::toward_negative), fpa::toward_negative),
                                     3.0, fpa::toward_negative);
    double const high = fpa::multiply(fpa::add(fpa::divide(1.0, 3.0, fpa::toward_positive),
                                               fpa::divide(1.0, 7.0, fpa::toward_positive), fpa::toward_positive),
                                      3.0, fpa::toward_positive);

    std::printf("naïf %g, erreur %g, somme exacte %g ; 10/7 dans [%.17g, %.17g], %g ulp\n", naive, e, exact, low, high,
                (high - low) / fpa::ulp(low));
    return exact == 1 && e == 1 && low < 10.0 / 7 && 10.0 / 7 < high ? 0 : 1;
}
