// Le concept wsl::number et ses traits (design/interfaces.md, décisions 59, 62, 74 et 75) : la
// liste fermée, l'ensemble représenté, la garantie.
#include <wsl/number.hpp>
#include <wsl/numbers.hpp>

#include <cstdint>
#include <cstdio>

namespace
{
    struct user_type
    {
    };
}

static_assert(wsl::number<double> && wsl::number<float> && wsl::number<int> && wsl::number<std::uint64_t>);
static_assert(wsl::number<wsl::integer> && wsl::number<wsl::rational> && wsl::number<wsl::rational const&>);
static_assert(!wsl::number<long double> && !wsl::number<bool> && !wsl::number<char> && !wsl::number<user_type>);
static_assert(wsl::number_set_v<double> == wsl::number_set::reals && wsl::guarantee_v<double> == wsl::guarantee::approximate);
static_assert(wsl::number_set_v<int> == wsl::number_set::integers && wsl::guarantee_v<int> == wsl::guarantee::exact);
static_assert(wsl::number_set_v<wsl::integer> == wsl::number_set::integers);
static_assert(wsl::number_set_v<wsl::rational> == wsl::number_set::rationals && wsl::guarantee_v<wsl::rational> == wsl::guarantee::exact);
static_assert(wsl::exact_number<wsl::rational> && !wsl::exact_number<double>);

int main()
{
    std::puts("numbers.traits : OK");
}
