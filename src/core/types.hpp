// Basic scalar and vector types shared by all modules (design doc §2.1 `core`).
#pragma once

#include <cmath>

namespace cfd2d {

using Real = double;

// 2D vector. Used for unit normals n and face area vectors S = n * dS.
struct Vec2 {
    Real x = 0.0;
    Real y = 0.0;
};

inline Vec2 operator*(Real s, Vec2 a) { return {s * a.x, s * a.y}; }
inline Vec2 operator-(Vec2 a) { return {-a.x, -a.y}; }
inline Vec2 operator+(Vec2 a, Vec2 b) { return {a.x + b.x, a.y + b.y}; }
inline Vec2 operator-(Vec2 a, Vec2 b) { return {a.x - b.x, a.y - b.y}; }
inline Real dot(Vec2 a, Vec2 b) { return a.x * b.x + a.y * b.y; }
inline Real norm(Vec2 a) { return std::sqrt(dot(a, a)); }
inline Real cross(Vec2 a, Vec2 b) { return a.x * b.y - a.y * b.x; }  // z component of a x b

} // namespace cfd2d
