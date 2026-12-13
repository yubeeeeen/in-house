// Unit tests for src/gas/ideal_gas.hpp
#include "gas/ideal_gas.hpp"

#include "doctest/doctest.h"

using namespace cfd2d;

TEST_CASE("primitive -> conservative -> primitive round trip") {
    const GasModel gas{1.4};
    const Prim states[] = {{1.0, 0.5, 0.0, 1.0 / 1.4}, {0.4, -2.0, 0.7, 0.2}, {5.0, 0.0, 0.0, 10.0}};
    for (const auto& W : states) {
        const Prim back = gas.toPrimitive(gas.toConservative(W));
        CHECK(back.rho == doctest::Approx(W.rho).epsilon(1e-14));
        CHECK(back.u == doctest::Approx(W.u).epsilon(1e-14));
        CHECK(back.v == doctest::Approx(W.v).epsilon(1e-14));
        CHECK(back.p == doctest::Approx(W.p).epsilon(1e-14));
    }
}

TEST_CASE("nondimensional freestream: p = 1/gamma, rho = 1 gives a = 1") {
    const GasModel gas{1.4};
    CHECK(gas.soundSpeed({1.0, 0.0, 0.0, 1.0 / 1.4}) == doctest::Approx(1.0));
}
