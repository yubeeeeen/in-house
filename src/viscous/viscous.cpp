#include "viscous/viscous.hpp"

#include <cmath>

namespace cfd2d::viscous {

Real Model::viscosity(Real T) const {
    if (!sutherland) return muRef;
    return muRef * std::pow(T, 1.5) * (1.0 + sutherlandS) / (T + sutherlandS);
}

namespace {
Vec2 corrected(Vec2 gL, Vec2 gR, Real dphi, Vec2 t, Real len) {
    const Vec2 avg = 0.5 * (gL + gR);
    return avg + (dphi / len - dot(avg, t)) * t;
}
}  // namespace

Gradient faceGradient(const Prim& L, const Prim& R, const Gradient& gL, const Gradient& gR, Vec2 xL, Vec2 xR,
                      Real gamma) {
    const Vec2 d = xR - xL;
    const Real len = norm(d);
    const Vec2 t = (1.0 / len) * d;
    return {corrected(gL.u, gR.u, R.u - L.u, t, len), corrected(gL.v, gR.v, R.v - L.v, t, len),
            corrected(gL.T, gR.T, temperature(R, gamma) - temperature(L, gamma), t, len)};
}

Stress stress(const Gradient& g, Real mu) {
    const Real div = g.u.x + g.v.y;
    return {mu * (2.0 * g.u.x - 2.0 / 3.0 * div), mu * (g.u.y + g.v.x), mu * (2.0 * g.v.y - 2.0 / 3.0 * div)};
}

Cons viscousFlux(const Prim& L, const Prim& R, const Gradient& g, Vec2 S, const Model& model, Real muT) {
    const Real u = 0.5 * (L.u + R.u), v = 0.5 * (L.v + R.v);
    const Real T = 0.5 * (temperature(L, model.gamma) + temperature(R, model.gamma));
    const Real mu = model.viscosity(T);
    const Real k = model.conductivity(mu) + muT / (model.prandtlTurb * (model.gamma - 1.0));
    const Stress t = stress(g, mu + muT);
    const Real qx = -k * g.T.x, qy = -k * g.T.y;
    return {0.0, t.xx * S.x + t.xy * S.y, t.xy * S.x + t.yy * S.y,
            (u * t.xx + v * t.xy - qx) * S.x + (u * t.xy + v * t.yy - qy) * S.y};
}

}  // namespace cfd2d::viscous
