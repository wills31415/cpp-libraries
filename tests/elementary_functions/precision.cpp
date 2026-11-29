// Étiquettes : precision long
// Précision des fonctions élémentaires dans les deux modes (design/interfaces.md, décisions 24
// à 27, 38) : déterministe (défaut ; le compilateur peut fusionner des produits) et portable
// (mêmes bits partout). Une fusion supprime un arrondi : les bornes, établies opération par
// opération, doivent tenir dans les deux modes. Les tests compilés avec -ffp-contract=fast
// (configurations FMA) l'éprouvent vraiment.

#include <wsl/elementary_functions.hpp>

#include "precision_common.hpp"

#include <bit>
#include <cmath>

namespace ef = wsl::elementary_functions;

namespace
{
    // pow exacte sans la voie rapide (milieux exacts, puis Ziv), pour éprouver la voie précise
    // sur tous les points.
    template <class Mode>
    double pow_without_fast_path(double x, double y)
    {
        double special = 0;
        bool negative = false;
        if (ef::detail::pow_special<Mode>(x, y, special, negative))
            return special;
        double const ax = std::abs(x);
        auto const [a_hi, a_lo] = ef::detail::pow_exponent<Mode>(ax, y);
        if (a_hi > 710.0 || a_hi < -746.0)
            return ef::pow(x, y, wsl::exact);
        auto const d = ef::detail::accurate::pow_midpoint<ef::detail::binary64>(ax, y);
        double const v = std::bit_cast<double>(d.decided ? d.bits : ef::detail::accurate::pow<ef::detail::binary64>(ax, y));
        return negative ? -v : v;
    }

    template <class Mode>
    void check_mode(char const* mode)
    {
        std::printf("--- mode %s\n", mode);
        check<double>("exp double", reference_data::exp_double, [](double x) { return ef::exp(x, Mode{}); }, 0.51);
        check<float>("exp float", reference_data::exp_float, [](float x) { return ef::exp(x, Mode{}); }, 0.5 + 0x1p-28);
        check<double>("exp2 double", reference_data::exp2_double, [](double x) { return ef::exp2(x, Mode{}); }, 0.51);
        check<float>("exp2 float", reference_data::exp2_float, [](float x) { return ef::exp2(x, Mode{}); }, 0.5 + 0x1p-28);
        check<double>("expm1 double", reference_data::expm1_double, [](double x) { return ef::expm1(x, Mode{}); }, 0.51);
        check<float>("expm1 float", reference_data::expm1_float, [](float x) { return ef::expm1(x, Mode{}); }, 0.5 + 0x1p-28);
        // Arrondi correct (wsl::exact) : erreur au plus 0,5 ulp, points proches d'un milieu compris.
        check<double>("exp double exacte", reference_data::exp_double, [](double x) { return ef::exp(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("exp float exacte", reference_data::exp_float, [](float x) { return ef::exp(x, Mode{}, wsl::exact); }, 0.5);
        check<double>("exp2 double exacte", reference_data::exp2_double, [](double x) { return ef::exp2(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("exp2 float exacte", reference_data::exp2_float, [](float x) { return ef::exp2(x, Mode{}, wsl::exact); }, 0.5);
        check<double>("expm1 double exacte", reference_data::expm1_double, [](double x) { return ef::expm1(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("expm1 float exacte", reference_data::expm1_float, [](float x) { return ef::expm1(x, Mode{}, wsl::exact); }, 0.5);
        check<double>("log double exacte", reference_data::log_double, [](double x) { return ef::log(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("log float exacte", reference_data::log_float, [](float x) { return ef::log(x, Mode{}, wsl::exact); }, 0.5);
        check<double>("log2 double exacte", reference_data::log2_double, [](double x) { return ef::log2(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("log2 float exacte", reference_data::log2_float, [](float x) { return ef::log2(x, Mode{}, wsl::exact); }, 0.5);
        check<double>("log10 double exacte", reference_data::log10_double, [](double x) { return ef::log10(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("log10 float exacte", reference_data::log10_float, [](float x) { return ef::log10(x, Mode{}, wsl::exact); }, 0.5);
        check<double>("log1p double exacte", reference_data::log1p_double, [](double x) { return ef::log1p(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("log1p float exacte", reference_data::log1p_float, [](float x) { return ef::log1p(x, Mode{}, wsl::exact); }, 0.5);
        check<double>("sin double exacte", reference_data::sin_double, [](double x) { return ef::sin(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("sin float exacte", reference_data::sin_float, [](float x) { return ef::sin(x, Mode{}, wsl::exact); }, 0.5);
        check<double>("cos double exacte", reference_data::cos_double, [](double x) { return ef::cos(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("cos float exacte", reference_data::cos_float, [](float x) { return ef::cos(x, Mode{}, wsl::exact); }, 0.5);
        check<double>("tan double exacte", reference_data::tan_double, [](double x) { return ef::tan(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("tan float exacte", reference_data::tan_float, [](float x) { return ef::tan(x, Mode{}, wsl::exact); }, 0.5);
        check<double>("atan double exacte", reference_data::atan_double, [](double x) { return ef::atan(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("atan float exacte", reference_data::atan_float, [](float x) { return ef::atan(x, Mode{}, wsl::exact); }, 0.5);
        check2<double>("atan2 double exacte", reference_data::atan2_double, [](double y, double x) { return ef::atan2(y, x, Mode{}, wsl::exact); }, 0.5);
        check2<float>("atan2 float exacte", reference_data::atan2_float, [](float y, float x) { return ef::atan2(y, x, Mode{}, wsl::exact); }, 0.5);
        check<double>("cbrt double exacte", reference_data::cbrt_double, [](double x) { return ef::cbrt(x, Mode{}, wsl::exact); }, 0.5);
        check<float>("cbrt float exacte", reference_data::cbrt_float, [](float x) { return ef::cbrt(x, Mode{}, wsl::exact); }, 0.5);
        check2<double>("hypot double exacte", reference_data::hypot_double, [](double x, double y) { return ef::hypot(x, y, Mode{}, wsl::exact); }, 0.5);
        check2<float>("hypot float exacte", reference_data::hypot_float, [](float x, float y) { return ef::hypot(x, y, Mode{}, wsl::exact); }, 0.5);
        check2<double>("pow double exacte", reference_data::pow_double, [](double x, double y) { return ef::pow(x, y, Mode{}, wsl::exact); }, 0.5);
        check2<float>("pow float exacte", reference_data::pow_float, [](float x, float y) { return ef::pow(x, y, Mode{}, wsl::exact); }, 0.5);
        check2<double>("pow double précise", reference_data::pow_double, pow_without_fast_path<Mode>, 0.5);
        // Décision exacte seule (sans la voie rapide, qui tranche presque tout) : sur tous les points.
        check<double>("cbrt double décision", reference_data::cbrt_double, [](double x) { return ef::detail::cbrt_correct<double, Mode>(x); }, 0.5);
        check<float>("cbrt float décision", reference_data::cbrt_float, [](float x) { return ef::detail::cbrt_correct<float, Mode>(x); }, 0.5);
        check2<double>("hypot double décision", reference_data::hypot_double, [](double x, double y) { return ef::detail::hypot_correct<double, Mode>(x, y); }, 0.5);
        check2<float>("hypot float décision", reference_data::hypot_float, [](float x, float y) { return ef::detail::hypot_correct<float, Mode>(x, y); }, 0.5);
        check<double>("log double", reference_data::log_double, [](double x) { return ef::log(x, Mode{}); }, 0.51);
        check<float>("log float", reference_data::log_float, [](float x) { return ef::log(x, Mode{}); }, 0.5 + 0x1p-28);
        check<double>("log2 double", reference_data::log2_double, [](double x) { return ef::log2(x, Mode{}); }, 0.51);
        check<float>("log2 float", reference_data::log2_float, [](float x) { return ef::log2(x, Mode{}); }, 0.5 + 0x1p-28);
        check<double>("log10 double", reference_data::log10_double, [](double x) { return ef::log10(x, Mode{}); }, 0.51);
        check<float>("log10 float", reference_data::log10_float, [](float x) { return ef::log10(x, Mode{}); }, 0.5 + 0x1p-28);
        check<double>("log1p double", reference_data::log1p_double, [](double x) { return ef::log1p(x, Mode{}); }, 0.51);
        check<float>("log1p float", reference_data::log1p_float, [](float x) { return ef::log1p(x, Mode{}); }, 0.5 + 0x1p-28);
        check2<double>("pow double", reference_data::pow_double, [](double x, double y) { return ef::pow(x, y, Mode{}); }, 0.51);
        check2<float>("pow float", reference_data::pow_float, [](float x, float y) { return ef::pow(x, y, Mode{}); }, 0.5 + 0x1p-28);
        check<double>("sin double", reference_data::sin_double, [](double x) { return ef::sin(x, Mode{}); }, 0.51);
        check<float>("sin float", reference_data::sin_float, [](float x) { return ef::sin(x, Mode{}); }, 0.5 + 0x1p-28);
        check<double>("cos double", reference_data::cos_double, [](double x) { return ef::cos(x, Mode{}); }, 0.51);
        check<float>("cos float", reference_data::cos_float, [](float x) { return ef::cos(x, Mode{}); }, 0.5 + 0x1p-28);
        check<double>("tan double", reference_data::tan_double, [](double x) { return ef::tan(x, Mode{}); }, 0.51);
        check<float>("tan float", reference_data::tan_float, [](float x) { return ef::tan(x, Mode{}); }, 0.5 + 0x1p-28);
        check<double>("atan double", reference_data::atan_double, [](double x) { return ef::atan(x, Mode{}); }, 0.51);
        check<float>("atan float", reference_data::atan_float, [](float x) { return ef::atan(x, Mode{}); }, 0.5 + 0x1p-28);
        check<double>("cbrt double", reference_data::cbrt_double, [](double x) { return ef::cbrt(x, Mode{}); }, 0.51);
        check<float>("cbrt float", reference_data::cbrt_float, [](float x) { return ef::cbrt(x, Mode{}); }, 0.5 + 0x1p-28);
        check2<double>("atan2 double", reference_data::atan2_double, [](double y, double x) { return ef::atan2(y, x, Mode{}); }, 0.51);
        check2<float>("atan2 float", reference_data::atan2_float, [](float y, float x) { return ef::atan2(y, x, Mode{}); }, 0.5 + 0x1p-28);
        check2<double>("hypot double", reference_data::hypot_double, [](double x, double y) { return ef::hypot(x, y, Mode{}); }, 0.51);
        check2<float>("hypot float", reference_data::hypot_float, [](float x, float y) { return ef::hypot(x, y, Mode{}); }, 0.5 + 0x1p-28);
    }
}

// Les étiquettes : défaut, explicites ; wsl::exact accepté par exp, exp2, expm1, log, log2,
// log10, log1p, sin, cos, tan, atan, atan2, cbrt, hypot, pow : toutes correctement arrondies.
static_assert(ef::exp(0.0) == 1.0 && ef::exp(0.0, wsl::portable) == 1.0 && ef::exp(0.0, wsl::deterministic) == 1.0);
static_assert(ef::exp(1.0, wsl::portable) == 0x1.5bf0a8b145769p+1);
static_assert(ef::exp(1.0, wsl::portable, wsl::approximate) == ef::exp(1.0, wsl::approximate, wsl::portable));
static_assert(ef::exp2(10.0) == 1024.0 && ef::expm1(0x1p-60, wsl::portable) == 0x1p-60);
template <class... M>
constexpr bool exp_accepts = requires { ef::exp(1.0, M{}...); };
static_assert(exp_accepts<> && exp_accepts<wsl::portable_t> && exp_accepts<wsl::deterministic_t, wsl::approximate_t>);
static_assert(!exp_accepts<wsl::portable_t, wsl::deterministic_t>);   // deux étiquettes d'un même axe
static_assert(!exp_accepts<int>);                                     // pas une étiquette
static_assert(exp_accepts<wsl::exact_t> && exp_accepts<wsl::exact_t, wsl::portable_t>);
static_assert(ef::exp(1.0, wsl::exact) == 0x1.5bf0a8b145769p+1 && ef::exp2(-1074.0, wsl::exact) == 0x1p-1074);
static_assert(ef::expm1(0x1p-60, wsl::exact) == 0x1p-60 && ef::exp(1.0f, wsl::exact) == 0x1.5bf0a8p+1f);
static_assert(ef::log2(8.0, wsl::exact) == 3.0 && ef::log10(1000.0, wsl::exact) == 3.0 && ef::log(1.0, wsl::exact) == 0.0);
template <class... M>
constexpr bool sqrt_accepts = requires { ef::sqrt(2.0, M{}...); };
static_assert(sqrt_accepts<wsl::exact_t> && sqrt_accepts<wsl::exact_t, wsl::portable_t>);   // sqrt l'est
static_assert(ef::sqrt(2.0, wsl::exact) == 0x1.6a09e667f3bcdp+0);
static_assert(ef::cbrt(27.0, wsl::exact) == 3.0 && ef::cbrt(-0x1p-1074, wsl::exact) == -0x1p-358 && ef::cbrt(2.0, wsl::exact) == 0x1.428a2f98d728bp+0
              && ef::cbrt(8.0f, wsl::exact) == 2.0f && ef::hypot(3.0, 4.0, wsl::exact) == 5.0);
// Milieu exact (triplet de Pythagore, c impair sur 54 bits) : arrondi au pair, c − 1.
static_assert(ef::hypot(0x1888a275aeb543p0, 0x182ecaddb65b7cp0, wsl::exact) == 0x2272dc059bf6c4p0);
// pow : milieux exacts ((2^27 − 1)², 3^5 2^-1075 sous-normal) au pair, cas exacts.
static_assert(ef::pow(134217727.0, 2.0, wsl::exact) == 0x1.ffffff8p+53 && ef::pow(3 * 0x1p-215, 5.0, wsl::exact) == 0x1.e8p-1068);
static_assert(ef::pow(4.0, 1.5, wsl::exact) == 8.0 && ef::pow(2.0, -1074.0, wsl::exact) == 0x1p-1074 && ef::pow(-3.0, 3.0, wsl::exact) == -27.0);
static_assert(ef::hypot(0x1p-1074, 0x1p-1074, wsl::exact) == 0x1p-1074 && ef::hypot(0x3p-1074, 0x4p-1074, wsl::exact) == 0x5p-1074);

int main()
{
    check_mode<wsl::deterministic_t>("déterministe");
    check_mode<wsl::portable_t>("portable");
    std::puts("elementary_functions.precision : OK");
}
