#pragma once
#include "csv.hpp"
#include <cmath>
#include <vector>
#include <string>
#include <stdexcept>
#include <algorithm>

namespace ft {

// Uniform square plate grid with N subdivisions: nodes 0..N on [0,1]^2.
// Flat field storage: index = i*(N+1) + j, i along x, j along y.
struct PlateGrid {
    int N;
    double h;
    int M; // N+1 nodes per axis
    explicit PlateGrid(int n = 64) : N(n), h(1.0 / n), M(n + 1) {}
    std::size_t id(int i, int j) const { return static_cast<std::size_t>(i) * M + j; }
    double at(const std::vector<double>& w, int i, int j) const { return w[id(i, j)]; }
};

// Correct 13-point composition of two 5-point Laplacians for the clamped
// Kirchhoff plate operator: L13 w ~ h^4 * nabla^4 w.
// coefficients: far axial +1 (4), diagonal +2 (4), near axial -8 (4), center 20.
inline void biharmonicApply(const PlateGrid& g, const std::vector<double>& pInterior,
                            std::vector<double>& outPhysical) {
    const int N = g.N, n = N - 1;
    const int W = N + 3;
    std::vector<double> E(static_cast<std::size_t>(W) * W, 0.0);
    auto eid = [&](int ei, int ej) -> std::size_t {
        return static_cast<std::size_t>(ei) * W + ej;
    };
    for (int i = 0; i <= N; ++i)
        for (int j = 0; j <= N; ++j)
            E[eid(i + 1, j + 1)] = (i >= 1 && i <= N - 1 && j >= 1 && j <= N - 1)
                                        ? pInterior[static_cast<std::size_t>((i - 1) * n + (j - 1))]
                                        : 0.0;
    // clamped ghost mirrors: w_{-1,*}=w_{1,*}, w_{N+1,*}=w_{N-1,*}, etc.
    for (int j = 0; j <= N; ++j) {
        E[eid(0, j + 1)] = E[eid(2, j + 1)];
        E[eid(N + 2, j + 1)] = E[eid(N, j + 1)];
    }
    for (int i = 0; i <= N; ++i) {
        E[eid(i + 1, 0)] = E[eid(i + 1, 2)];
        E[eid(i + 1, N + 2)] = E[eid(i + 1, N)];
    }
    E[eid(0, 0)] = E[eid(2, 2)];
    E[eid(0, N + 2)] = E[eid(2, N)];
    E[eid(N + 2, 0)] = E[eid(N, 2)];
    E[eid(N + 2, N + 2)] = E[eid(N, N)];
    auto Ev = [&](int ei, int ej) -> double { return E[eid(ei, ej)]; };
    outPhysical.assign(static_cast<std::size_t>(n) * n, 0.0);
    const double invh4 = 1.0 / std::pow(g.h, 4.0);
    static const int offDi[13] = {2, -2, 0, 0, 1, 1, -1, -1, 1, -1, 0, 0, 0};
    static const int offDj[13] = {0, 0, 2, -2, 1, -1, 1, -1, 0, 0, 1, -1, 0};
    static const double coef[13] = {1, 1, 1, 1, 2, 2, 2, 2, -8, -8, -8, -8, 20};
    for (int ii = 0; ii < n; ++ii) {
        int ci = ii + 2; // E row of interior node i=ii+1 -> E index i+1 = ii+2
        for (int jj = 0; jj < n; ++jj) {
            int cj = jj + 2;
            double s = 0.0;
            for (int k = 0; k < 13; ++k)
                s += coef[k] * Ev(ci + offDi[k], cj + offDj[k]);
            outPhysical[static_cast<std::size_t>(ii) * n + jj] = s * invh4;
        }
    }
}

// Matrix-free CG solve of nabla^4 w = q/D on the clamped plate.
// q is a full (N+1)^2 field (only interior values used). Returns full w grid.
struct SolveResult {
    std::vector<double> w;
    int iterations = 0;
    double relResidual = 0.0;
};

inline SolveResult solveClampedPlate(const PlateGrid& g, const std::vector<double>& q,
                                     double D = 1.0, double tol = 1e-10, int maxIter = 20000) {
    const int N = g.N, n = N - 1;
    if (static_cast<int>(q.size()) != g.M * g.M)
        throw std::runtime_error("载荷网格尺寸与 PlateGrid 不一致");
    std::vector<double> rhs(static_cast<std::size_t>(n) * n);
    for (int i = 1; i <= N - 1; ++i)
        for (int j = 1; j <= N - 1; ++j)
            rhs[static_cast<std::size_t>((i - 1) * n + (j - 1))] = q[g.id(i, j)] / D;

    std::vector<double> p(n * n, 0.0), r(n * n), z(n * n), Ap(n * n), tmp(n * n);
    auto op = [&](const std::vector<double>& x, std::vector<double>& y) {
        biharmonicApply(g, x, y);
    };
    op(p, tmp);
    for (std::size_t k = 0; k < p.size(); ++k) r[k] = rhs[k] - tmp[k];
    z = r;
    double rz = 0.0, bn = 0.0;
    for (double v : r) rz += v * v;
    for (double v : rhs) bn += v * v;
    bn = std::sqrt(bn);
    if (bn == 0.0) bn = 1.0;
    double rn = std::sqrt(rz);
    int it = 0;
    for (; it < maxIter; ++it) {
        op(z, Ap);
        double zAp = 0.0;
        for (std::size_t k = 0; k < z.size(); ++k) zAp += z[k] * Ap[k];
        if (zAp <= 0.0) break;
        double alpha = rz / zAp;
        double r2new = 0.0;
        for (std::size_t k = 0; k < p.size(); ++k) {
            p[k] += alpha * z[k];
            r[k] -= alpha * Ap[k];
            r2new += r[k] * r[k];
        }
        rn = std::sqrt(r2new);
        if (rn < tol * bn) { ++it; break; }
        double beta = r2new / rz;
        rz = r2new;
        for (std::size_t k = 0; k < z.size(); ++k) z[k] = r[k] + beta * z[k];
    }
    SolveResult res;
    res.iterations = it;
    res.relResidual = rn / bn;
    res.w.assign(g.M * g.M, 0.0); // clamped boundaries stay zero
    for (int i = 1; i <= N - 1; ++i)
        for (int j = 1; j <= N - 1; ++j)
            res.w[g.id(i, j)] = p[static_cast<std::size_t>((i - 1) * n + (j - 1))];
    return res;
}

// Second x-derivative with central differences interior and third-order
// one-sided stencils at the clamped-grid edges (values at boundary are 0).
inline std::vector<double> curvatureX(const PlateGrid& g, const std::vector<double>& w) {
    const int N = g.N, M = g.M;
    std::vector<double> c(M * M, 0.0);
    const double h2 = g.h * g.h;
    for (int j = 0; j <= N; ++j) {
        for (int i = 1; i <= N - 1; ++i)
            c[g.id(i, j)] = (w[g.id(i + 1, j)] - 2 * w[g.id(i, j)] + w[g.id(i - 1, j)]) / h2;
        c[g.id(0, j)] = (2 * w[g.id(0, j)] - 5 * w[g.id(1, j)] + 4 * w[g.id(2, j)] - w[g.id(3, j)]) / h2;
        c[g.id(N, j)] = (2 * w[g.id(N, j)] - 5 * w[g.id(N - 1, j)] + 4 * w[g.id(N - 2, j)] -
                         w[g.id(N - 3, j)]) / h2;
    }
    return c;
}

inline std::vector<double> curvatureY(const PlateGrid& g, const std::vector<double>& w) {
    const int N = g.N, M = g.M;
    std::vector<double> c(M * M, 0.0);
    const double h2 = g.h * g.h;
    for (int i = 0; i <= N; ++i) {
        for (int j = 1; j <= N - 1; ++j)
            c[g.id(i, j)] = (w[g.id(i, j + 1)] - 2 * w[g.id(i, j)] + w[g.id(i, j - 1)]) / h2;
        c[g.id(i, 0)] = (2 * w[g.id(i, 0)] - 5 * w[g.id(i, 1)] + 4 * w[g.id(i, 2)] - w[g.id(i, 3)]) / h2;
        c[g.id(i, N)] = (2 * w[g.id(i, N)] - 5 * w[g.id(i, N - 1)] + 4 * w[g.id(i, N - 2)] -
                         w[g.id(i, N - 3)]) / h2;
    }
    return c;
}

inline double bilinearSample(const PlateGrid& g, const std::vector<double>& w, double x, double y) {
    double fx = std::max(0.0, std::min<double>(g.N, x / g.h));
    double fy = std::max(0.0, std::min<double>(g.N, y / g.h));
    int i0 = std::min(static_cast<int>(std::floor(fx)), g.N - 1);
    int j0 = std::min(static_cast<int>(std::floor(fy)), g.N - 1);
    double tx = fx - i0, ty = fy - j0;
    double a = w[g.id(i0, j0)], b = w[g.id(i0 + 1, j0)];
    double c = w[g.id(i0, j0 + 1)], d = w[g.id(i0 + 1, j0 + 1)];
    return a * (1 - tx) * (1 - ty) + b * tx * (1 - ty) + c * (1 - tx) * ty + d * tx * ty;
}

// Actuator influence kernel: clamped plate response to a unit distributed
// contact patch centred at (ax,ay), normalised so the displacement at the
// actuator point equals one (command displacement -> added field c*g).
inline std::vector<double> actuatorKernel(const PlateGrid& g, double ax, double ay, double D = 1.0) {
    std::vector<double> q(g.M * g.M, 0.0);
    int i0 = static_cast<int>(std::lround(ax * g.N));
    int j0 = static_cast<int>(std::lround(ay * g.N));
    double sum = 0.0;
    for (int di = -1; di <= 1; ++di)
        for (int dj = -1; dj <= 1; ++dj) {
            int i = i0 + di, j = j0 + dj;
            if (i >= 0 && i <= g.N && j >= 0 && j <= g.N) {
                q[g.id(i, j)] = 1.0 / 9.0;
                sum += 1.0 / 9.0;
            }
        }
    // normalise total patch load to 1
    if (sum > 0)
        for (double& v : q) v /= sum;
    SolveResult sr = solveClampedPlate(g, q, D);
    double scale = bilinearSample(g, sr.w, ax, ay);
    if (std::abs(scale) < 1e-12) throw std::runtime_error("调整点核在作用点取值为零");
    for (double& v : sr.w) v /= scale;
    return sr.w;
}

// Region mask over grid nodes for a rectangle (inclusive, tiny epsilon).
inline std::vector<char> regionMask(const PlateGrid& g, double x0, double x1, double y0, double y1) {
    std::vector<char> mask(g.M * g.M, 0);
    const double eps = 1e-9;
    for (int i = 0; i <= g.N; ++i) {
        double x = i * g.h;
        if (x < x0 - eps || x > x1 + eps) continue;
        for (int j = 0; j <= g.N; ++j) {
            double y = j * g.h;
            if (y >= y0 - eps && y <= y1 + eps) mask[g.id(i, j)] = 1;
        }
    }
    return mask;
}

struct WindowMetrics {
    double maxAbsW = 0.0;
    double maxAbsCx = 0.0;
    double maxAbsCy = 0.0;
    std::size_t nodes = 0;
};

inline WindowMetrics measureWindow(const PlateGrid& g, const std::vector<double>& w,
                                  const std::vector<double>& cx, const std::vector<double>& cy,
                                  const std::vector<char>& mask) {
    (void)g;
    WindowMetrics m;
    for (std::size_t k = 0; k < mask.size(); ++k) {
        if (!mask[k]) continue;
        ++m.nodes;
        m.maxAbsW = std::max(m.maxAbsW, std::abs(w[k]));
        m.maxAbsCx = std::max(m.maxAbsCx, std::abs(cx[k]));
        m.maxAbsCy = std::max(m.maxAbsCy, std::abs(cy[k]));
    }
    return m;
}

} // namespace ft
