// Identités des familles (design/interfaces.md, décision 56) : elles viennent avec la loi, quels
// que soient les en-têtes inclus (ici, seulement les lois et measure_theory).
#include <wsl/measure_theory.hpp>
#include <wsl/probability/laws/exponential.hpp>
#include <wsl/probability/laws/normal.hpp>
#include <wsl/probability/laws/poisson.hpp>

#include <cassert>
#include <cstdio>
#include <optional>
#include <type_traits>
#include <utility>

namespace meas = wsl::measure_theory;
namespace laws = wsl::probability::laws;

// Image affine : membre pushforward (toujours vraie : le type de la famille ; sous condition :
// l'image générique, qui prend les fonctions de la famille).
static_assert(std::is_same_v<decltype(meas::pushforward(laws::normal<>{}, meas::affine({.scale = 2}))), laws::normal<>>);
static_assert(std::is_same_v<decltype(meas::pushforward(laws::exponential<>{}, meas::affine({.scale = 2}))),
                             meas::pushforward_measure<laws::exponential<>, meas::affine_map>>);
// Convolution : fonction amie cachée, dans les deux ordres.
static_assert(std::is_same_v<decltype(meas::convolution(std::declval<laws::poisson<>>(), std::declval<laws::poisson<>>())), laws::poisson<>>);
static_assert(std::is_same_v<decltype(meas::convolution(laws::exponential<>{}, laws::exponential<>{}))::family_type, laws::gamma<>>);
static_assert(std::is_same_v<decltype(meas::convolution(std::declval<laws::exponential<>>(), std::declval<laws::gamma<>>()))::family_type, laws::gamma<>>);

int main()
{
    laws::exponential const E({.rate = 2.0});
    auto const S = meas::pushforward(E, meas::affine({.scale = 4}));                 // E(1/2), exactement
    assert(S.cdf(1.0) == laws::exponential({.rate = 0.5}).cdf(1.0));
    auto const G = meas::convolution(E, laws::gamma({.rate = 2.0, .shape = 2.5}));    // gamma(3,5, 2)
    assert(G.family() && G.family()->shape() == 3.5);
    auto const H = meas::convolution(laws::gamma({.rate = 2.0, .shape = 2.5}), laws::exponential({.rate = 3.0}));
    assert(!H.family());                                                                // intensités différentes
    std::puts("measure_theory.identities : OK");
}
