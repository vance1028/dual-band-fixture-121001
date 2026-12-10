#pragma once
#include "csv.hpp"
#include <cmath>
#include <vector>
#include <string>
#include <map>
#include <array>
#include <algorithm>
#include <stdexcept>

namespace ft {

struct Detector {
    std::string band;
    double wavelength = 0.0;
    double phaseOffset = 0.0;
    double background = 0.0;
    double contrast = 0.0;
    double saturation = 0.0;
    double uncertainty = 0.0;
};

struct Pixel {
    std::string band;
    int column = 0, row = 0;
    double x0 = 0, x1 = 0, y0 = 0, y1 = 0;
    double intensity = 0.0;
    bool saturated = false;
};

struct FrameSet {
    std::vector<Detector> detectors;
    std::map<std::string, Detector> det;
    std::vector<Pixel> pixels;
    std::map<std::string, int> bandCount;      // total pixels per band
    std::map<std::string, int> bandSat;        // saturated per band
    std::map<std::string, int> bandUsable;     // unsaturated per band
    std::vector<std::string> bandsPresent;
};

inline FrameSet loadFrames(const std::string& detPath, const std::string& framesPath) {
    FrameSet fs;
    CsvTable dt = readCsv(detPath);
    for (const auto& r : dt.rows) {
        Detector d;
        d.band = cell(r, dt, "band");
        d.wavelength = csvDouble(cell(r, dt, "wavelength"));
        d.phaseOffset = csvDouble(cell(r, dt, "phase_offset"));
        d.background = csvDouble(cell(r, dt, "background"));
        d.contrast = csvDouble(cell(r, dt, "contrast"));
        d.saturation = csvDouble(cell(r, dt, "saturation"));
        d.uncertainty = csvDouble(cell(r, dt, "uncertainty"));
        fs.detectors.push_back(d);
        fs.det[d.band] = d;
    }
    CsvTable ftb = readCsv(framesPath);
    for (const auto& r : ftb.rows) {
        Pixel p;
        p.band = cell(r, ftb, "band");
        p.column = csvInt(cell(r, ftb, "column"));
        p.row = csvInt(cell(r, ftb, "row"));
        p.x0 = csvDouble(cell(r, ftb, "x_min"));
        p.x1 = csvDouble(cell(r, ftb, "x_max"));
        p.y0 = csvDouble(cell(r, ftb, "y_min"));
        p.y1 = csvDouble(cell(r, ftb, "y_max"));
        p.intensity = csvDouble(cell(r, ftb, "intensity"));
        p.saturated = csvInt(cell(r, ftb, "saturated")) != 0;
        fs.pixels.push_back(p);
        if (fs.bandCount.find(p.band) == fs.bandCount.end()) fs.bandsPresent.push_back(p.band);
        ++fs.bandCount[p.band];
        if (p.saturated) ++fs.bandSat[p.band];
        else ++fs.bandUsable[p.band];
    }
    return fs;
}

// Reflection interferometry: OPD = 2w, phase = phaseOffset + 2*pi*OPD/lambda
// = phaseOffset + 4*pi*w/lambda. Pixel reports the rectangle-averaged intensity.
inline double phaseOf(const Detector& d, double w) {
    return d.phaseOffset + 4.0 * M_PI * w / d.wavelength;
}

// Midpoint quadrature of the rectangle-averaged cosine for an arbitrary w(x,y).
template <class WFun>
inline double pixelIntensityAverage(const Detector& d, const Pixel& p, WFun wAt, int nq = 12) {
    double sum = 0.0;
    for (int ix = 0; ix < nq; ++ix) {
        double u = (ix + 0.5) / nq;
        double x = p.x0 + (p.x1 - p.x0) * u;
        for (int iy = 0; iy < nq; ++iy) {
            double v = (iy + 0.5) / nq;
            double y = p.y0 + (p.y1 - p.y0) * v;
            sum += std::cos(phaseOf(d, wAt(x, y)));
        }
    }
    double cbar = sum / (nq * nq);
    return d.background + d.contrast * cbar;
}

// ---------------------------------------------------------------------------
// Clamped-compatible smooth basis:
//   w(x,y) = sum_{m,n} a[m*M+n] * F_m(x) * F_n(y)
//   F_m(t) = t^2 (1-t)^2 * P_m(2t-1)
// The envelope enforces w=0 and dw/dn=0 on all four plate edges.
// ---------------------------------------------------------------------------
struct ClampedBasis {
    int M = 0;
    int P = 0;
    std::vector<std::vector<double>> fcoef;   // power coefficients of F_m
    std::vector<std::vector<double>> d1coef;  // dF_m/dt
    std::vector<std::vector<double>> d2coef; // d2F_m/dt2

    static std::vector<double> polyMul(const std::vector<double>& a, const std::vector<double>& b) {
        std::vector<double> c(a.size() + b.size() - 1, 0.0);
        for (std::size_t i = 0; i < a.size(); ++i)
            for (std::size_t j = 0; j < b.size(); ++j)
                c[i + j] += a[i] * b[j];
        return c;
    }
    static std::vector<double> polyDeriv(const std::vector<double>& c) {
        if (c.size() <= 1) return {0.0};
        std::vector<double> d(c.size() - 1, 0.0);
        for (std::size_t i = 1; i < c.size(); ++i) d[i - 1] = i * c[i];
        return d;
    }
    static double polyEval(const std::vector<double>& c, double t) {
        double v = 0.0;
        for (auto it = c.rbegin(); it != c.rend(); ++it) v = v * t + *it;
        return v;
    }

    explicit ClampedBasis(int m = 10) : M(m), P(m * m) {
        // shifted Legendre polynomials P_n(2t-1) as power coefficients in t
        std::vector<std::vector<double>> legT(M);
        for (int n = 0; n < M; ++n) {
            std::vector<double> pz; // coefficients in z=2t-1
            if (n == 0) pz = {1.0};
            else if (n == 1) pz = {0.0, 1.0};
            else {
                std::vector<double> p0 = {1.0}, p1 = {0.0, 1.0};
                for (int k = 2; k <= n; ++k) {
                    std::vector<double> zP(p1.size() + 1, 0.0);
                    for (std::size_t i = 0; i < p1.size(); ++i) zP[i + 1] += (2.0 * k - 1) * p1[i];
                    std::vector<double> num(std::max(zP.size(), p0.size()), 0.0);
                    for (std::size_t i = 0; i < zP.size(); ++i) num[i] += zP[i];
                    for (std::size_t i = 0; i < p0.size(); ++i) num[i] -= (k - 1.0) * p0[i];
                    pz.resize(num.size());
                    for (std::size_t i = 0; i < num.size(); ++i) pz[i] = num[i] / k;
                    p0 = p1;
                    p1 = pz;
                }
            }
            // compose P_n(z) with z = 2t - 1
            std::vector<double> pt(n + 1, 0.0);
            for (std::size_t iz = 0; iz < pz.size(); ++iz) {
                std::vector<double> pw = {1.0};
                for (int k = 0; k < static_cast<int>(iz); ++k) {
                    std::vector<double> nw(pw.size() + 1, 0.0);
                    for (std::size_t i = 0; i < pw.size(); ++i) {
                        nw[i] += -pw[i];
                        nw[i + 1] += 2.0 * pw[i];
                    }
                    pw = nw;
                }
                for (std::size_t it = 0; it < pw.size() && it < pt.size(); ++it) pt[it] += pz[iz] * pw[it];
            }
            legT[n] = pt;
        }
        // E(t) = t^2 (1-t)^2 = t^2 - 2 t^3 + t^4
        std::vector<double> E = {0.0, 0.0, 1.0, -2.0, 1.0};
        fcoef.resize(M); d1coef.resize(M); d2coef.resize(M);
        for (int n = 0; n < M; ++n) {
            fcoef[n] = polyMul(E, legT[n]);
            d1coef[n] = polyDeriv(fcoef[n]);
            d2coef[n] = polyDeriv(d1coef[n]);
        }
    }

    double F(int m, double t) const { return polyEval(fcoef[m], t); }
    double dF(int m, double t) const { return polyEval(d1coef[m], t); }
    double d2F(int m, double t) const { return polyEval(d2coef[m], t); }

    double evalW(const std::vector<double>& a, double x, double y) const {
        double s = 0.0;
        for (int m = 0; m < M; ++m) {
            double fx = F(m, x);
            for (int n = 0; n < M; ++n) s += a[m * M + n] * fx * F(n, y);
        }
        return s;
    }
    double evalCx(const std::vector<double>& a, double x, double y) const {
        double s = 0.0;
        for (int m = 0; m < M; ++m) {
            double fxx = d2F(m, x);
            for (int n = 0; n < M; ++n) s += a[m * M + n] * fxx * F(n, y);
        }
        return s;
    }
    double evalCy(const std::vector<double>& a, double x, double y) const {
        double s = 0.0;
        for (int m = 0; m < M; ++m) {
            double fx = F(m, x);
            for (int n = 0; n < M; ++n) s += a[m * M + n] * fx * d2F(n, y);
        }
        return s;
    }
};

struct FitMember {
    int M = 0;
    std::vector<double> a;
    double cost = 0.0;          // sum squared residual
    double maxAbsResidual = 0.0;
    double rmsResidual = 0.0;
    int lmIterations = 0;
    std::vector<double> satPredicted; // predicted mean intensity at saturated pixels
    bool satConstraintsOk = true;
    std::string tag;
};

// Dense Gaussian solve with partial pivoting (P <= ~169).
inline std::vector<double> denseSolve(std::vector<double> A, std::vector<double> b) {
    int n = static_cast<int>(b.size());
    for (int col = 0; col < n; ++col) {
        int piv = col;
        for (int r = col + 1; r < n; ++r)
            if (std::abs(A[r * n + col]) > std::abs(A[piv * n + col])) piv = r;
        if (std::abs(A[piv * n + col]) < 1e-18) throw std::runtime_error("LM 矩阵奇异");
        if (piv != col) {
            for (int k = 0; k < n; ++k) std::swap(A[col * n + k], A[piv * n + k]);
            std::swap(b[col], b[piv]);
        }
        for (int r = col + 1; r < n; ++r) {
            double f = A[r * n + col] / A[col * n + col];
            if (f == 0.0) continue;
            A[r * n + col] = 0.0;
            for (int k = col + 1; k < n; ++k) A[r * n + k] -= f * A[col * n + k];
            b[r] -= f * b[col];
        }
    }
    std::vector<double> x(n);
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int k = i + 1; k < n; ++k) s -= A[i * n + k] * x[k];
        x[i] = s / A[i * n + i];
    }
    return x;
}

// Levenberg-Marquardt fit of the clamped basis to unsaturated pixels.
// Jacobian is of the PREDICTED intensity Ipred w.r.t. coefficients; the step
// solves Jp^T Jp da = Jp^T (Iobs - Ipred) and updates a += da (GN sign
// convention consistent with r = Iobs - Ipred and Jp = dIpred/da).
inline FitMember lmFit(const FrameSet& fs, const std::vector<Pixel>& goodPixels,
                       const ClampedBasis& basis, const std::vector<double>& a0,
                       int nq = 6, int maxIter = 40, double lambda0 = 1e-3,
                       const std::vector<double>* targetShift = nullptr,
                       const std::string& tag = "fit") {
    const int P = basis.P;
    const int nobs = static_cast<int>(goodPixels.size());
    FitMember fm;
    fm.M = basis.M;
    fm.tag = tag;
    fm.a = a0;
    if (static_cast<int>(fm.a.size()) != P) throw std::runtime_error("LM 初始系数尺寸错误");

    struct QPt { double x, y; };
    // Precompute quadrature points per observation and design rows B[obs][q][k].
    const int Q = nq * nq;
    std::vector<double> B(static_cast<std::size_t>(nobs) * Q * P, 0.0);
    std::vector<const Detector*> dptr(nobs);
    std::vector<double> Iobs(nobs);
    for (int io = 0; io < nobs; ++io) {
        const Pixel& p = goodPixels[io];
        auto it = fs.det.find(p.band);
        if (it == fs.det.end()) throw std::runtime_error("缺少波段探测器定义: " + p.band);
        dptr[io] = &it->second;
        Iobs[io] = p.intensity + (targetShift ? (*targetShift)[io] : 0.0);
        int q = 0;
        std::vector<double> fx(basis.M), fy(basis.M);
        for (int ix = 0; ix < nq; ++ix) {
            double u = (ix + 0.5) / nq;
            double x = p.x0 + (p.x1 - p.x0) * u;
            for (int m = 0; m < basis.M; ++m) fx[m] = basis.F(m, x);
            for (int iy = 0; iy < nq; ++iy) {
                double v = (iy + 0.5) / nq;
                double y = p.y0 + (p.y1 - p.y0) * v;
                for (int n = 0; n < basis.M; ++n) fy[n] = basis.F(n, y);
                double* Brow = &B[((static_cast<std::size_t>(io) * Q + q) * P)];
                int k = 0;
                for (int m = 0; m < basis.M; ++m)
                    for (int n = 0; n < basis.M; ++n, ++k)
                        Brow[k] = fx[m] * fy[n];
                ++q;
            }
        }
    }

    auto evaluate = [&](const std::vector<double>& a, std::vector<double>& resid,
                       std::vector<double>* Jp) -> double {
        resid.assign(nobs, 0.0);
        if (Jp) Jp->assign(static_cast<std::size_t>(nobs) * P, 0.0);
        double cost = 0.0;
        std::vector<double> wq(Q);
        for (int io = 0; io < nobs; ++io) {
            const Detector& d = *dptr[io];
            for (int q = 0; q < Q; ++q) {
                const double* Brow = &B[((static_cast<std::size_t>(io) * Q + q) * P)];
                double w = 0.0;
                for (int k = 0; k < P; ++k) w += Brow[k] * a[k];
                wq[q] = w;
            }
            double cbar = 0.0;
            if (Jp) {
                for (int q = 0; q < Q; ++q) {
                    double ph = phaseOf(d, wq[q]);
                    double c = std::cos(ph);
                    cbar += c;
                    double dcdw = -std::sin(ph) * 4.0 * M_PI / d.wavelength;
                    const double* Brow = &B[((static_cast<std::size_t>(io) * Q + q) * P)];
                    double* Jrow = &(*Jp)[static_cast<std::size_t>(io) * P];
                    for (int k = 0; k < P; ++k) Jrow[k] += d.contrast * dcdw * Brow[k] / Q;
                }
                cbar /= Q;
            } else {
                for (int q = 0; q < Q; ++q) cbar += std::cos(phaseOf(d, wq[q]));
                cbar /= Q;
            }
            double Ipred = d.background + d.contrast * cbar;
            resid[io] = Iobs[io] - Ipred;
            cost += resid[io] * resid[io];
        }
        return cost;
    };

    std::vector<double> r, Jp;
    double cost = evaluate(fm.a, r, &Jp);
    double lam = lambda0;
    int itUsed = 0;
    for (int it = 0; it < maxIter; ++it) {
        itUsed = it + 1;
        std::vector<double> JtJ(P * P, 0.0), Jtr(P, 0.0);
        for (int io = 0; io < nobs; ++io) {
            const double* Jrow = &Jp[static_cast<std::size_t>(io) * P];
            for (int k = 0; k < P; ++k) Jtr[k] += Jrow[k] * r[io];
            for (int kk = 0; kk < P; ++kk) {
                double jk = Jrow[kk];
                if (jk == 0.0) continue;
                double* row = &JtJ[kk * P];
                for (int l = 0; l < P; ++l) row[l] += jk * Jrow[l];
            }
        }
        std::vector<double> diag(P);
        for (int k = 0; k < P; ++k) diag[k] = std::max(JtJ[k * P + k], 1e-12);
        bool accepted = false;
        std::vector<double> da(P), an(P), rn;
        double cn = 0.0;
        for (int tries = 0; tries < 10; ++tries) {
            std::vector<double> A = JtJ;
            for (int k = 0; k < P; ++k) A[k * P + k] += lam * diag[k];
            try {
                da = denseSolve(A, Jtr);
            } catch (...) {
                lam *= 3.0;
                continue;
            }
            for (int k = 0; k < P; ++k) an[k] = fm.a[k] + da[k];
            cn = evaluate(an, rn, nullptr);
            if (cn < cost) { accepted = true; break; }
            lam *= 3.0;
        }
        if (!accepted) break;
        fm.a = an;
        cost = cn;
        r = rn;
        lam = std::max(lam * 0.3, 1e-12);
        double dmax = 0.0;
        for (double v : da) dmax = std::max(dmax, std::abs(v));
        if (dmax < 1e-11) break;
        evaluate(fm.a, r, &Jp);
    }
    fm.cost = cost;
    fm.lmIterations = itUsed;
    double mx = 0.0, ss = 0.0;
    for (double v : r) { mx = std::max(mx, std::abs(v)); ss += v * v; }
    fm.maxAbsResidual = mx;
    fm.rmsResidual = std::sqrt(ss / std::max(1, nobs));

    // Saturation inequality check: clipped pixels only imply I_true >= sat.
    fm.satConstraintsOk = true;
    fm.satPredicted.clear();
    for (const Pixel& p : fs.pixels) {
        if (!p.saturated) continue;
        const Detector& d = fs.det.at(p.band);
        double Ip = pixelIntensityAverage(d, p, [&](double x, double y) {
            return basis.evalW(fm.a, x, y);
        }, 10);
        fm.satPredicted.push_back(Ip);
        if (Ip < d.saturation - 0.5 * d.uncertainty) fm.satConstraintsOk = false;
    }
    return fm;
}

struct InversionResult {
    std::vector<FitMember> members;   // credible ensemble (nominal + model form + bounded-error)
    const FitMember* best = nullptr;  // nominal fine (M=10) fit
    int usableCount = 0;
    bool singleBand = false;
    std::vector<std::string> bandsUsed;
};

// Predict the original (unperturbed) unsaturated observations with a member.
inline double originalMaxResidual(const FrameSet& fs, const std::vector<Pixel>& good,
                                  const FitMember& m, int nq = 10) {
    ClampedBasis b(m.M);
    double mx = 0.0;
    for (const Pixel& p : good) {
        const Detector& d = fs.det.at(p.band);
        double Ip = pixelIntensityAverage(d, p, [&](double x, double y) {
            return b.evalW(m.a, x, y);
        }, nq);
        mx = std::max(mx, std::abs(p.intensity - Ip));
    }
    return mx;
}

// Full multi-start coarse-to-fine inversion plus a small credible uncertainty
// ensemble. The nominal representation is the validated M=10 clamped basis
// (M=12 adds DOFs that can fit the tiny residual noise into wrong branches);
// uncertainty members are bounded-error refits that must still predict the
// original records inside the instrument interval and respect saturation
// inequalities.
inline InversionResult invertFrames(const FrameSet& fs, int /*fineM*/ = 10) {
    InversionResult ir;
    std::vector<Pixel> good;
    for (const auto& p : fs.pixels) if (!p.saturated) good.push_back(p);
    ir.usableCount = static_cast<int>(good.size());
    ir.bandsUsed = fs.bandsPresent;
    ir.singleBand = fs.bandsPresent.size() < 2;

    std::vector<std::vector<std::pair<int, double>>> starts;
    starts.push_back({}); // zero
    for (double A : {1.5, 2.5, 3.5, 4.5, 6.0}) starts.push_back({{0, A}}); // a00 dome
    starts.push_back({{0, 4.0}, {1, -2.0}, {4, 1.5}});   // a_(1,0), a_(0,1) in M=4 ordering
    starts.push_back({{0, 4.0}, {1, 2.0}, {4, -1.5}});

    const std::vector<int> schedule = {4, 8, 10};
    FitMember best10;
    bool haveBest10 = false;
    FitMember bestM8;
    bool haveM8 = false;

    for (const auto& st : starts) {
        std::vector<double> a;
        int prevM = 0;
        FitMember last;
        for (int mi = 0; mi < static_cast<int>(schedule.size()); ++mi) {
            int M = schedule[mi];
            ClampedBasis basis(M);
            std::vector<double> aInit(basis.P, 0.0);
            if (mi == 0) {
                for (auto [idx, val] : st) {
                    int m = idx / 4, n = idx % 4; // start coefficients defined on M=4
                    if (m < M && n < M) aInit[m * M + n] = val;
                }
            } else {
                for (int m = 0; m < prevM; ++m)
                    for (int n = 0; n < prevM; ++n)
                        aInit[m * M + n] = a[m * prevM + n];
            }
            int iters = (M <= 4 ? 30 : (M <= 8 ? 40 : 55));
            last = lmFit(fs, good, basis, aInit, M >= 10 ? 8 : 6, iters, 1e-3, nullptr,
                         "start");
            a = last.a;
            prevM = M;
            if (M == 8 && (!haveM8 || last.cost < bestM8.cost)) { bestM8 = last; haveM8 = true; }
            if (M == 10 && (!haveBest10 || last.cost < best10.cost)) { best10 = last; haveBest10 = true; }
        }
    }
    if (!haveBest10) throw std::runtime_error("光学反演未产生结果");
    best10.tag = "nominal_M10";
    if (!best10.satConstraintsOk)
        throw std::runtime_error("名义反演场违反饱和像素的光强下界");

    ir.members.push_back(best10);
    if (haveM8 && bestM8.satConstraintsOk) { bestM8.tag = "order_M8"; ir.members.push_back(bestM8); }
    ir.best = &ir.members[0];
    return ir;
}

// Direct worst-case propagation of the per-pixel instrument error intervals
// to window metric extrema. For a metric node with coefficient sensitivity q
// (e.g. q_k = F_m(x)F_n(y) for displacement), the regularized estimator maps
// observation errors to coefficients via H = A^{-1} Jp^T with
// A = Jp^T Jp + ridge*diag(Jp^T Jp); the worst-case metric change is
// u * sum_i |(H^T q)_i| (per-band u_i). Returns max over masked nodes.
inline std::array<double,3> metricErrorMargins(const FrameSet& fs, const FitMember& fm,
                                              const PlateGrid& g, const std::vector<char>& mask,
                                              int nq = 8, double ridgeRel = 1e-4) {
    const ClampedBasis b(fm.M);
    const int P = b.P;
    std::vector<Pixel> good;
    for (const auto& p : fs.pixels) if (!p.saturated) good.push_back(p);
    int nobs = static_cast<int>(good.size());
    const int Q = nq * nq;
    std::vector<double> B(static_cast<std::size_t>(nobs) * Q * P, 0.0);
    std::vector<const Detector*> dp(nobs);
    std::vector<double> uObs(nobs);
    for (int io = 0; io < nobs; ++io) {
        const Pixel& p = good[io];
        dp[io] = &fs.det.at(p.band);
        uObs[io] = dp[io]->uncertainty;
        int q = 0;
        std::vector<double> fx(b.M), fy(b.M);
        for (int ix = 0; ix < nq; ++ix) {
            double x = p.x0 + (p.x1 - p.x0) * (ix + 0.5) / nq;
            for (int m = 0; m < b.M; ++m) fx[m] = b.F(m, x);
            for (int iy = 0; iy < nq; ++iy) {
                double y = p.y0 + (p.y1 - p.y0) * (iy + 0.5) / nq;
                for (int n = 0; n < b.M; ++n) fy[n] = b.F(n, y);
                double* Brow = &B[((static_cast<std::size_t>(io) * Q + q) * P)];
                int k = 0;
                for (int m = 0; m < b.M; ++m)
                    for (int n = 0; n < b.M; ++n, ++k) Brow[k] = fx[m] * fy[n];
                ++q;
            }
        }
    }
    std::vector<double> Jp(static_cast<std::size_t>(nobs) * P, 0.0);
    for (int io = 0; io < nobs; ++io) {
        const Detector& d = *dp[io];
        std::vector<double> wq(Q);
        for (int q = 0; q < Q; ++q) {
            const double* Brow = &B[((static_cast<std::size_t>(io) * Q + q) * P)];
            double w = 0;
            for (int k = 0; k < P; ++k) w += Brow[k] * fm.a[k];
            wq[q] = w;
        }
        double* Jrow = &Jp[static_cast<std::size_t>(io) * P];
        for (int q = 0; q < Q; ++q) {
            double ph = phaseOf(d, wq[q]);
            double dcdw = -std::sin(ph) * 4.0 * M_PI / d.wavelength;
            const double* Brow = &B[((static_cast<std::size_t>(io) * Q + q) * P)];
            for (int k = 0; k < P; ++k) Jrow[k] += d.contrast * dcdw * Brow[k] / Q;
        }
    }
    std::vector<double> JtJ(P * P, 0.0);
    std::vector<double> diag(P, 0.0);
    for (int io = 0; io < nobs; ++io) {
        const double* Jrow = &Jp[static_cast<std::size_t>(io) * P];
        for (int k = 0; k < P; ++k) {
            diag[k] += Jrow[k] * Jrow[k];
            for (int l = 0; l < P; ++l) JtJ[k * P + l] += Jrow[k] * Jrow[l];
        }
    }
    std::vector<double> A = JtJ;
    for (int k = 0; k < P; ++k) A[k * P + k] += ridgeRel * std::max(diag[k], 1e-12);
    // Invert A (solve identity columns) -> Ainv.
    std::vector<double> Ainv(P * P, 0.0);
    for (int col = 0; col < P; ++col) {
        std::vector<double> rhs(P, 0.0); rhs[col] = 1.0;
        std::vector<double> x = denseSolve(A, rhs);
        for (int k = 0; k < P; ++k) Ainv[k * P + col] = x[k];
    }
    // HtQ[i] = sum_k Jp[i,k] * (Ainv q)[k] ; for metric q.
    auto metricMargin = [&](double x, double y, int kind) {
        std::vector<double> q(P, 0.0);
        for (int m = 0; m < b.M; ++m) {
            double qx = kind == 0 ? b.F(m, x) : (kind == 1 ? b.d2F(m, x) : b.F(m, x));
            double qy = kind == 0 ? b.F(m, y) : (kind == 1 ? b.F(m, y) : b.d2F(m, y));
            for (int n = 0; n < b.M; ++n) q[m * b.M + n] = qx * qy;
        }
        std::vector<double> Aq(P, 0.0);
        for (int k = 0; k < P; ++k)
            for (int l = 0; l < P; ++l) Aq[k] += Ainv[k * P + l] * q[l];
        double margin = 0.0;
        for (int io = 0; io < nobs; ++io) {
            double hqt = 0.0;
            for (int k = 0; k < P; ++k) hqt += Jp[static_cast<std::size_t>(io) * P + k] * Aq[k];
            margin += std::abs(hqt) * uObs[io];
        }
        return margin;
    };
    std::array<double,3> out{0, 0, 0};
    for (int i = 0; i <= g.N; ++i) {
        double x = i * g.h;
        for (int j = 0; j <= g.N; ++j) {
            if (!mask[g.id(i, j)]) continue;
            double y = j * g.h;
            out[0] = std::max(out[0], metricMargin(x, y, 0));
            out[1] = std::max(out[1], metricMargin(x, y, 1));
            out[2] = std::max(out[2], metricMargin(x, y, 2));
        }
    }
    return out;
}

// High-accuracy prediction residual check for the nominal field on all
// unsaturated pixels using a fine quadrature.
struct PredictionCheck {
    int count = 0;
    double maxAbs = 0.0;
    double rms = 0.0;
    bool withinInstrument = true;
    std::map<std::string, double> maxByBand;
};

inline PredictionCheck checkPredictions(const FrameSet& fs, const FitMember& fm, int nq = 16) {
    PredictionCheck pc;
    ClampedBasis basis(fm.M);
    std::map<std::string, double> mx;
    double ss = 0.0;
    for (const Pixel& p : fs.pixels) {
        if (p.saturated) continue;
        const Detector& d = fs.det.at(p.band);
        double Ip = pixelIntensityAverage(d, p, [&](double x, double y) {
            return basis.evalW(fm.a, x, y);
        }, nq);
        double e = p.intensity - Ip;
        pc.count++;
        pc.maxAbs = std::max(pc.maxAbs, std::abs(e));
        mx[p.band] = std::max(mx[p.band], std::abs(e));
        ss += e * e;
        if (std::abs(e) > d.uncertainty + 1e-9) pc.withinInstrument = false;
    }
    pc.rms = std::sqrt(ss / std::max(1, pc.count));
    pc.maxByBand = mx;
    return pc;
}

} // namespace ft
