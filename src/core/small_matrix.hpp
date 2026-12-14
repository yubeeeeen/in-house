// 4 x 4 blocks for the implicit operators: product, inverse, block-tridiagonal solve.
#pragma once

#include "core/types.hpp"

#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cfd2d {

using Vec4 = std::array<Real, 4>;
using Mat4 = std::array<std::array<Real, 4>, 4>;

inline Mat4 identity4(Real s = 1.0) {
    Mat4 a{};
    for (int k = 0; k < 4; ++k) a[k][k] = s;
    return a;
}
inline Vec4 mul(const Mat4& a, const Vec4& x) {
    Vec4 y{};
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) y[r] += a[r][c] * x[c];
    return y;
}
inline Mat4 mul(const Mat4& a, const Mat4& b) {
    Mat4 y{};
    for (int r = 0; r < 4; ++r)
        for (int k = 0; k < 4; ++k)
            for (int c = 0; c < 4; ++c) y[r][c] += a[r][k] * b[k][c];
    return y;
}
inline Mat4 sub(const Mat4& a, const Mat4& b) {
    Mat4 y{};
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) y[r][c] = a[r][c] - b[r][c];
    return y;
}
inline Vec4 sub(const Vec4& a, const Vec4& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]}; }

// Inverse by Gauss-Jordan elimination with partial pivoting; throws for a singular block.
inline Mat4 inverse(Mat4 a) {
    Mat4 inv = identity4();
    for (int c = 0; c < 4; ++c) {
        int p = c;
        for (int r = c + 1; r < 4; ++r)
            if (std::fabs(a[r][c]) > std::fabs(a[p][c])) p = r;
        if (std::fabs(a[p][c]) < 1e-300) throw std::runtime_error("inverse: singular 4x4 block");
        std::swap(a[c], a[p]);
        std::swap(inv[c], inv[p]);
        const Real d = 1.0 / a[c][c];
        for (int k = 0; k < 4; ++k) {
            a[c][k] *= d;
            inv[c][k] *= d;
        }
        for (int r = 0; r < 4; ++r) {
            if (r == c) continue;
            const Real f = a[r][c];
            if (f == 0.0) continue;
            for (int k = 0; k < 4; ++k) {
                a[r][k] -= f * a[c][k];
                inv[r][k] -= f * inv[c][k];
            }
        }
    }
    return inv;
}

// Block-tridiagonal system  lower[k] x[k-1] + diag[k] x[k] + upper[k] x[k+1] = rhs[k], k = 0..n-1
// (lower[0] and upper[n-1] unused), block Thomas algorithm split into factorization and solve so one
// factorization serves several right-hand sides.
// factor: diag[k] <- (diag[k] - lower[k] upper'[k-1])^-1, upper[k] <- diag[k] upper[k] (= upper'[k]).
inline void factorBlockTridiagonal(const std::vector<Mat4>& lower, std::vector<Mat4>& diag, std::vector<Mat4>& upper) {
    const int n = static_cast<int>(diag.size());
    for (int k = 0; k < n; ++k) {
        if (k > 0) diag[k] = sub(diag[k], mul(lower[k], upper[k - 1]));
        diag[k] = inverse(diag[k]);
        if (k < n - 1) upper[k] = mul(diag[k], upper[k]);
    }
}
// solve with the factors (rhs overwritten by x)
inline void solveFactoredBlockTridiagonal(const std::vector<Mat4>& lower, const std::vector<Mat4>& diagInv,
                                          const std::vector<Mat4>& upperScaled, std::vector<Vec4>& rhs) {
    const int n = static_cast<int>(rhs.size());
    for (int k = 0; k < n; ++k) {
        if (k > 0) rhs[k] = sub(rhs[k], mul(lower[k], rhs[k - 1]));
        rhs[k] = mul(diagInv[k], rhs[k]);
    }
    for (int k = n - 2; k >= 0; --k) rhs[k] = sub(rhs[k], mul(upperScaled[k], rhs[k + 1]));
}
inline void solveBlockTridiagonal(const std::vector<Mat4>& lower, std::vector<Mat4>& diag, std::vector<Mat4>& upper,
                                  std::vector<Vec4>& rhs) {
    factorBlockTridiagonal(lower, diag, upper);
    solveFactoredBlockTridiagonal(lower, diag, upper, rhs);
}

}  // namespace cfd2d
