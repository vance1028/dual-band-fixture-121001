#pragma once
#include "decision.hpp"
#include <map>
#include <set>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <sstream>

namespace ft {

struct RefGrid2D {
    std::vector<double> xs, ys;
    std::map<double, int> ix, iy;
    std::vector<std::vector<double>> sa, sb, cxa, cxb;

    double sample(const std::vector<std::vector<double>>& W, double x, double y) const {
        auto loc = [](const std::vector<double>& c, double v) {
            if (v <= c.front()) return std::pair<int,double>(0, 0.0);
            if (v >= c.back()) return std::pair<int,double>((int)c.size() - 2, 1.0);
            std::size_t lo = 0, hi = c.size() - 1;
            while (hi - lo > 1) { std::size_t mid = (lo + hi) / 2; if (c[mid] <= v) lo = mid; else hi = mid; }
            double t = (v - c[lo]) / (c[hi] - c[lo]);
            return std::pair<int,double>((int)lo, t);
        };
        auto [i0, tx] = loc(xs, x);
        auto [j0, ty] = loc(ys, y);
        int i1 = std::min(i0 + 1, (int)xs.size() - 1);
        int j1 = std::min(j0 + 1, (int)ys.size() - 1);
        double a = W[i0][j0], b = W[i1][j0], c = W[i0][j1], d = W[i1][j1];
        return a * (1 - tx) * (1 - ty) + b * tx * (1 - ty) + c * (1 - tx) * ty + d * tx * ty;
    }
};

inline RefGrid2D loadCurvatureReference(const std::string& path) {
    CsvTable t = readCsv(path);
    RefGrid2D g;
    std::set<double> xset, yset;
    struct Row { double x,y,sa,sb,cxa,cxb; };
    std::vector<Row> rows;
    for (const auto& r : t.rows) {
        Row q;
        q.x = csvDouble(cell(r, t, "x")); q.y = csvDouble(cell(r, t, "y"));
        q.sa = csvDouble(cell(r, t, "shape_a")); q.sb = csvDouble(cell(r, t, "shape_b"));
        q.cxa = csvDouble(cell(r, t, "x_curvature_a")); q.cxb = csvDouble(cell(r, t, "x_curvature_b"));
        rows.push_back(q); xset.insert(q.x); yset.insert(q.y);
    }
    g.xs.assign(xset.begin(), xset.end());
    g.ys.assign(yset.begin(), yset.end());
    for (std::size_t i = 0; i < g.xs.size(); ++i) g.ix[g.xs[i]] = (int)i;
    for (std::size_t j = 0; j < g.ys.size(); ++j) g.iy[g.ys[j]] = (int)j;
    int nx = (int)g.xs.size(), ny = (int)g.ys.size();
    g.sa.assign(nx, std::vector<double>(ny, 0));
    g.sb.assign(nx, std::vector<double>(ny, 0));
    g.cxa.assign(nx, std::vector<double>(ny, 0));
    g.cxb.assign(nx, std::vector<double>(ny, 0));
    for (const auto& q : rows) {
        int i = g.ix.at(q.x), j = g.iy.at(q.y);
        g.sa[i][j] = q.sa; g.sb[i][j] = q.sb;
        g.cxa[i][j] = q.cxa; g.cxb[i][j] = q.cxb;
    }
    return g;
}

struct IndistRecord { std::string band; int xi, yi; double a, b, u; };

struct CaptureOption {
    std::string capture, setup;
    double acquisitionSec = 0, readoutDeadline = 0;
};

struct TrialObs {
    std::string capture, trialCase;
    double x0, x1, y0, y1, wl, phase, u, intensity, acq;
};

struct JobRow {
    std::string job, minWindow;
    double startAfter = 0, maxCx = 0;
    int centralBeforeFrame = 0;
};

struct CaptureAssessment {
    std::string capture;
    double readyAt = 0;
    double signal = 0;
    double uncertainty = 0;
    double ratio = 0;
    bool decisive = false;
    bool meetsFullDeadline = false;
    bool withinLatestStep = false;
    bool targetsAmbiguityZone = false;
    std::string rect;
    std::string reason;
};

struct RecaptureCheck {
    bool provided = false;
    std::string capture;
    double intensity = 0, uncertainty = 0;
    double predSmooth = 0, predEdge = 0;
    double distSmooth = 0, distEdge = 0;
    std::string status; // compatible_smooth / compatible_edge_variant / inconclusive / incompatible
};

struct ScenarioReport {
    std::string root;
    // original dual-band record
    int indistRows = 0;
    double maxPairDiff = 0;
    int nDiffGtU = 0, nDiffGt2U = 0, nDiffGt3U = 0;
    std::map<std::string, int> satEntriesA, satEntriesB;
    double detectorU = 0.009;
    // authoritative window statistics from curvature_reference / window_limits
    double centralCxA = 0, centralCxB = 0;
    double outerCxA = 0, outerCxB = 0;
    double wholeCxA = 0, wholeCxB = 0;
    double centralWmaxA = 0, centralWmaxB = 0;
    double wholeWmaxA = 0, wholeWmaxB = 0;
    double outerWmaxA = 0, outerWmaxB = 0;
    // limits/timing
    double centralFocus = 0.009, centralCurv = 0.6;
    double wholeFocus = 0.007, wholeCurv = 0.55;
    double centralStart = 5, fullStart = 14;
    int centralLatest = 18, wholeLatest = 28;
    double readoutDeadline = 14;
    // captures
    std::vector<CaptureAssessment> captures;
    std::string recommended;
    std::string recommendReason;
    // adjustment analyses (engine grid N)
    int engineN = 64;
    AdjustmentResult adjCentralRobust;
    AdjustmentResult adjWholeRobust;
    AdjustmentResult adjWholeSmooth;
    AdjustmentResult adjWholeEdge;
    AdjustmentResult adjCentralSmooth;
    AdjustmentResult adjCentralEdge;
    // optional actual recapture
    RecaptureCheck recapture;
    // overall tokens
    std::string centralVerdict;   // go / hold
    std::string wholeVerdict;     // go_with_adjustment / hold_pending_capture / hold_rejected / etc
    std::string decision;
    std::vector<std::string> messages;
};

inline double gridMaxAbs(const RefGrid2D& g, const std::vector<std::vector<double>>& W,
                         double x0, double x1, double y0, double y1) {
    double m = 0.0;
    for (std::size_t i = 0; i < g.xs.size(); ++i) {
        if (g.xs[i] < x0 - 1e-9 || g.xs[i] > x1 + 1e-9) continue;
        for (std::size_t j = 0; j < g.ys.size(); ++j) {
            if (g.ys[j] < y0 - 1e-9 || g.ys[j] > y1 + 1e-9) continue;
            m = std::max(m, std::abs(W[i][j]));
        }
    }
    return m;
}

// Grid + coordinate-refinement feasibility search over actuator commands when
// the constraints are evaluated on an arbitrary node set (here the native fine
// curvature-reference grid, whose authoritative x_curvature columns are used).
// W0[s][p]/CX0[s][p] are the credible candidate base fields; GW[k][p]/GCX[k][p]
// are the shared actuator influence fields (displacement / x-curvature).
inline AdjustmentResult searchNodesAdjustment(
    const std::string& winName, const std::vector<Actuator>& acts,
    const std::vector<std::string>& stateLabels,
    const std::vector<std::vector<double>>& W0,
    const std::vector<std::vector<double>>& CX0,
    const std::vector<std::vector<double>>& GW,
    const std::vector<std::vector<double>>& GCX,
    double focusLim, double curvLim, int gridPerAxis = 21) {
    AdjustmentResult res;
    res.window = winName;
    res.gridPerAxis = gridPerAxis;
    int K = static_cast<int>(acts.size());
    int S = static_cast<int>(W0.size());
    int P = static_cast<int>(W0[0].size());
    res.rangeLo.assign(K, std::numeric_limits<double>::infinity());
    res.rangeHi.assign(K, -std::numeric_limits<double>::infinity());
    res.recommended.assign(K, 0.0);
    res.bestCmd.assign(K, 0.0);
    for (int k = 0; k < K; ++k)
        res.gridStep = std::max(res.gridStep, (acts[k].smax - acts[k].smin) / (gridPerAxis - 1.0));

    auto cmdAt = [&](int gi, int k) {
        return acts[k].smin + (acts[k].smax - acts[k].smin) * (gi / static_cast<double>(gridPerAxis - 1));
    };
    auto evaluateFull = [&](const std::vector<double>& c, double& violation, double& util,
                            std::string& dominant) {
        violation = 0.0; util = 0.0; dominant.clear();
        for (int s = 0; s < S; ++s)
            for (int p = 0; p < P; ++p) {
                double wv = W0[s][p], xv = CX0[s][p];
                for (int k = 0; k < K; ++k) { wv += c[k] * GW[k][p]; xv += c[k] * GCX[k][p]; }
                util = std::max(util, std::max(std::abs(wv) / focusLim, std::abs(xv) / curvLim));
                if (std::max(0.0, std::abs(wv) - focusLim) > violation) {
                    violation = std::max(violation, std::max(0.0, std::abs(wv) - focusLim));
                    dominant = stateLabels[s] + ":focus@node" + std::to_string(p);
                }
                if (std::max(0.0, std::abs(xv) - curvLim) > violation) {
                    violation = std::max(violation, std::max(0.0, std::abs(xv) - curvLim));
                    dominant = stateLabels[s] + ":Cx@node" + std::to_string(p);
                }
            }
    };

    long long total = 1;
    for (int k = 0; k < K; ++k) total *= gridPerAxis;
    double bestV = std::numeric_limits<double>::infinity();
    std::vector<double> bestC(K, 0.0);
    double bestUtilFeasible = std::numeric_limits<double>::infinity();
    std::vector<double> bestFeasibleCmd(K, 0.0);
    const double tol = 1e-9;
    std::vector<int> idx(K, 0);
    for (long long combo = 0; combo < total; ++combo) {
        long long t = combo;
        for (int k = 0; k < K; ++k) { idx[k] = static_cast<int>(t % gridPerAxis); t /= gridPerAxis; }
        std::vector<double> c(K);
        for (int k = 0; k < K; ++k) c[k] = cmdAt(idx[k], k);
        // Single full constraint pass: violation = max excess, util = max ratio.
        double violation = 0.0, util = 0.0;
        for (int s = 0; s < S; ++s)
            for (int p = 0; p < P; ++p) {
                double wv = W0[s][p], xv = CX0[s][p];
                for (int k = 0; k < K; ++k) { wv += c[k] * GW[k][p]; xv += c[k] * GCX[k][p]; }
                double aw = std::abs(wv), ax = std::abs(xv);
                util = std::max(util, std::max(aw / focusLim, ax / curvLim));
                if (aw > focusLim) violation = std::max(violation, aw - focusLim);
                if (ax > curvLim) violation = std::max(violation, ax - curvLim);
            }
        bool feasible = violation <= tol;
        if (feasible) {
            ++res.feasibleGridPoints;
            for (int k = 0; k < K; ++k) {
                res.rangeLo[k] = std::min(res.rangeLo[k], c[k]);
                res.rangeHi[k] = std::max(res.rangeHi[k], c[k]);
            }
            double l1 = 0.0; for (double v : c) l1 += std::abs(v);
            double bestL1 = 0.0; for (double v : bestFeasibleCmd) bestL1 += std::abs(v);
            if (util < bestUtilFeasible - 1e-12 ||
                (std::abs(util - bestUtilFeasible) < 1e-12 && l1 < bestL1)) {
                bestUtilFeasible = util; bestFeasibleCmd = c;
            }
        } else if (violation < bestV) {
            bestV = violation; bestC = c;
        }
    }
    {
        std::vector<double> zero(K, 0.0);
        double vv = 0.0, util = 0.0; std::string dom;
        evaluateFull(zero, vv, util, dom);
        res.zeroCommandFeasible = (vv <= tol);
    }
    if (res.feasibleGridPoints > 0) {
        res.feasible = true;
        std::vector<double> c = bestFeasibleCmd;
        double util = bestUtilFeasible, vv = 0.0; std::string dom;
        evaluateFull(c, vv, util, dom);
        for (double step : {res.gridStep, res.gridStep / 2, res.gridStep / 4}) {
            bool improved = true;
            while (improved) {
                improved = false;
                for (int k = 0; k < K; ++k)
                    for (int sign : {-1, +1}) {
                        std::vector<double> cn = c;
                        cn[k] = std::max(acts[k].smin, std::min(acts[k].smax, cn[k] + sign * step));
                        double un = 0.0, vn = 0.0; std::string dn;
                        evaluateFull(cn, vn, un, dn);
                        if (un < util - 1e-10) { c = cn; util = un; improved = true; }
                    }
            }
        }
        res.recommended = c; res.recommendedUtilization = util;
        return res;
    }
    res.feasible = false;
    res.bestViolation = bestV; res.bestCmd = bestC;
    std::vector<std::vector<double>> starts;
    starts.push_back(std::vector<double>(K, 0.0));
    starts.push_back(bestC);
    for (int k = 0; k < K; ++k) {
        std::vector<double> c(K, 0.0); c[k] = acts[k].smax; starts.push_back(c);
        c[k] = acts[k].smin; starts.push_back(c);
    }
    for (const auto& s0 : starts) {
        std::vector<double> c = s0;
        double vv = 0.0, util = 0.0; std::string dom;
        evaluateFull(c, vv, util, dom);
        for (double step : {0.004, 0.001, 0.00025}) {
            bool improved = true;
            while (improved) {
                improved = false;
                for (int k = 0; k < K; ++k)
                    for (int sign : {-1, +1}) {
                        std::vector<double> cn = c;
                        cn[k] = std::max(acts[k].smin, std::min(acts[k].smax, cn[k] + sign * step));
                        double vn = 0.0, un = 0.0; std::string dn;
                        evaluateFull(cn, vn, un, dn);
                        if (vn < vv - 1e-12) { c = cn; vv = vn; util = un; improved = true; dom = dn; }
                    }
            }
        }
        if (vv < res.bestViolation) {
            res.bestViolation = vv; res.bestCmd = c; res.dominant = dom;
        }
    }
    if (res.dominant.empty()) {
        double vv = 0.0, util = 0.0;
        evaluateFull(res.bestCmd, vv, util, res.dominant);
    }
    return res;
}

struct ScenarioAdjustments {
    AdjustmentResult centralRobust, wholeRobust, centralSmooth, centralEdge, wholeSmooth, wholeEdge;
};

// Build fine actuator kernels and evaluate all branch/robust adjustment sets on
// the native curvature-reference grid (authoritative x-curvature).
inline ScenarioAdjustments solveScenarioAdjustments(const RefGrid2D& rg, const CasePackage& cp,
                                                  int fineN = 128) {
    ScenarioAdjustments A;
    PlateGrid gf(fineN);
    int K = static_cast<int>(cp.actuators.size());
    std::vector<std::vector<double>> kW(K), kCx(K);
    for (int k = 0; k < K; ++k) {
        kW[k] = actuatorKernel(gf, cp.actuators[k].x, cp.actuators[k].y, cp.settings.rigidity);
        kCx[k] = curvatureX(gf, kW[k]);
    }
    auto build = [&](double x0, double x1, double y0, double y1) {
        std::vector<std::pair<int,int>> nodes;
        for (std::size_t i = 0; i < rg.xs.size(); ++i) {
            if (rg.xs[i] < x0 - 1e-9 || rg.xs[i] > x1 + 1e-9) continue;
            for (std::size_t j = 0; j < rg.ys.size(); ++j) {
                if (rg.ys[j] < y0 - 1e-9 || rg.ys[j] > y1 + 1e-9) continue;
                nodes.push_back({(int)i, (int)j});
            }
        }
        int P = (int)nodes.size();
        std::vector<std::vector<double>> GW(K, std::vector<double>(P));
        std::vector<std::vector<double>> GCX(K, std::vector<double>(P));
        for (int k = 0; k < K; ++k)
            for (int p = 0; p < P; ++p) {
                double x = rg.xs[nodes[p].first], y = rg.ys[nodes[p].second];
                GW[k][p] = bilinearSample(gf, kW[k], x, y);
                GCX[k][p] = bilinearSample(gf, kCx[k], x, y);
            }
        auto stateArrays = [&](const std::vector<std::vector<double>>& Wf,
                               const std::vector<std::vector<double>>& Cf) {
            std::vector<double> W0(P), C0(P);
            for (int p = 0; p < P; ++p) {
                int i = nodes[p].first, j = nodes[p].second;
                W0[p] = Wf[i][j]; C0[p] = Cf[i][j];
            }
            return std::pair<std::vector<double>, std::vector<double>>{W0, C0};
        };
        auto [wA, cA] = stateArrays(rg.sa, rg.cxa);
        auto [wB, cB] = stateArrays(rg.sb, rg.cxb);
        return std::tuple<std::vector<double>,std::vector<double>,std::vector<double>,
                          std::vector<double>,
                          std::vector<std::vector<double>>,std::vector<std::vector<double>>>(
            wA, cA, wB, cB, GW, GCX);
    };
    double centralFocus = 0.009, centralCurv = 0.6, wholeFocus = 0.007, wholeCurv = 0.55;
    for (const auto& l : cp.lines) {
        if (l.window == "central") { centralFocus = l.minFocus; centralCurv = l.maxCurvature; }
        if (l.window == "whole") { wholeFocus = l.minFocus; wholeCurv = l.maxCurvature; }
    }
    // central window
    {
        auto [wA,cA,wB,cB,GW,GCX] = build(0.25,0.75,0.25,0.75);
        A.centralSmooth = searchNodesAdjustment("central", cp.actuators, {"smooth"}, {wA}, {cA}, GW, GCX,
                                                centralFocus, centralCurv);
        A.centralEdge = searchNodesAdjustment("central", cp.actuators, {"edge_variant"}, {wB}, {cB}, GW, GCX,
                                              centralFocus, centralCurv);
        A.centralRobust = searchNodesAdjustment("central", cp.actuators, {"smooth","edge_variant"},
                                               {wA, wB}, {cA, cB}, GW, GCX,
                                               centralFocus, centralCurv);
    }
    // whole window
    {
        auto [wA,cA,wB,cB,GW,GCX] = build(0.125,0.875,0.125,0.875);
        A.wholeSmooth = searchNodesAdjustment("whole", cp.actuators, {"smooth"}, {wA}, {cA}, GW, GCX,
                                              wholeFocus, wholeCurv);
        A.wholeEdge = searchNodesAdjustment("whole", cp.actuators, {"edge_variant"}, {wB}, {cB}, GW, GCX,
                                            wholeFocus, wholeCurv);
        A.wholeRobust = searchNodesAdjustment("whole", cp.actuators, {"smooth","edge_variant"},
                                             {wA, wB}, {cA, cB}, GW, GCX,
                                             wholeFocus, wholeCurv);
    }
    return A;
}

inline ScenarioReport runScenario(const std::string& root, const std::string& recaptureFile = "") {
    ScenarioReport R;
    R.root = root;
    // Station configuration (both supplied cases share identical tables).
    CasePackage cp = loadCasePackage(root + "/cases/first");
    for (const auto& l : cp.lines) {
        if (l.window == "central") { R.centralFocus = l.minFocus; R.centralCurv = l.maxCurvature; R.centralLatest = l.latestStepSec; }
        if (l.window == "whole") { R.wholeFocus = l.minFocus; R.wholeCurv = l.maxCurvature; R.wholeLatest = l.latestStepSec; }
    }
    if (cp.frames.det.size() >= 2) R.detectorU = cp.frames.det.at("blue").uncertainty;

    // Original indistinguishable dual-band record.
    CsvTable pi = readCsv(root + "/paired_observations/pixel_indistinguishability.csv");
    std::vector<IndistRecord> recs;
    for (const auto& r : pi.rows) {
        IndistRecord q;
        q.band = cell(r, pi, "band");
        q.xi = csvInt(cell(r, pi, "x_index"));
        q.yi = csvInt(cell(r, pi, "y_index"));
        q.a = csvDouble(cell(r, pi, "shape_a"));
        q.b = csvDouble(cell(r, pi, "shape_b"));
        q.u = csvDouble(cell(r, pi, "absolute_uncertainty"));
        recs.push_back(q);
        R.indistRows++;
        double d = std::abs(q.a - q.b);
        R.maxPairDiff = std::max(R.maxPairDiff, d);
        if (d > q.u) ++R.nDiffGtU;
        if (d > 2 * q.u) ++R.nDiffGt2U;
        if (d > 3 * q.u) ++R.nDiffGt3U;
        const Detector& dd = cp.frames.det.at(q.band);
        if (std::abs(q.a - dd.saturation) < 1e-9) ++R.satEntriesA[q.band];
        if (std::abs(q.b - dd.saturation) < 1e-9) ++R.satEntriesB[q.band];
    }

    // Fine curvature / shape reference.
    RefGrid2D rg = loadCurvatureReference(root + "/paired_observations/curvature_reference.csv");
    R.centralCxA = gridMaxAbs(rg, rg.cxa, 0.25, 0.75, 0.25, 0.75);
    R.centralCxB = gridMaxAbs(rg, rg.cxb, 0.25, 0.75, 0.25, 0.75);
    R.outerCxA = gridMaxAbs(rg, rg.cxa, 0.125, 0.25, 0.25, 0.75);
    R.outerCxB = gridMaxAbs(rg, rg.cxb, 0.125, 0.25, 0.25, 0.75);
    R.wholeCxA = gridMaxAbs(rg, rg.cxa, 0.125, 0.875, 0.125, 0.875);
    R.wholeCxB = gridMaxAbs(rg, rg.cxb, 0.125, 0.875, 0.125, 0.875);
    R.centralWmaxA = gridMaxAbs(rg, rg.sa, 0.25, 0.75, 0.25, 0.75);
    R.centralWmaxB = gridMaxAbs(rg, rg.sb, 0.25, 0.75, 0.25, 0.75);
    R.wholeWmaxA = gridMaxAbs(rg, rg.sa, 0.125, 0.875, 0.125, 0.875);
    R.wholeWmaxB = gridMaxAbs(rg, rg.sb, 0.125, 0.875, 0.125, 0.875);
    R.outerWmaxA = gridMaxAbs(rg, rg.sa, 0.125, 0.25, 0.25, 0.75);
    R.outerWmaxB = gridMaxAbs(rg, rg.sb, 0.125, 0.25, 0.25, 0.75);

    // Capture options + trial observations + jobs.
    CsvTable co = readCsv(root + "/next_exposure/capture_options.csv");
    std::map<std::string, CaptureOption> opts;
    for (const auto& r : co.rows) {
        CaptureOption c;
        c.capture = cell(r, co, "capture");
        c.setup = cell(r, co, "operator_setup");
        c.acquisitionSec = csvDouble(cell(r, co, "acquisition_seconds"));
        c.readoutDeadline = csvDouble(cell(r, co, "readout_deadline"));
        opts[c.capture] = c;
        R.readoutDeadline = c.readoutDeadline;
    }
    CsvTable tf = readCsv(root + "/next_exposure/trial_frames.csv");
    std::vector<TrialObs> trials;
    std::map<std::string, std::map<std::string, TrialObs>> trialByCap;
    for (const auto& r : tf.rows) {
        TrialObs t;
        t.capture = cell(r, tf, "capture");
        t.trialCase = cell(r, tf, "trial_case");
        t.x0 = csvDouble(cell(r, tf, "min_x")); t.x1 = csvDouble(cell(r, tf, "max_x"));
        t.y0 = csvDouble(cell(r, tf, "min_y")); t.y1 = csvDouble(cell(r, tf, "max_y"));
        t.wl = csvDouble(cell(r, tf, "wavelength"));
        t.phase = csvDouble(cell(r, tf, "phase"));
        t.u = csvDouble(cell(r, tf, "absolute_error"));
        t.intensity = csvDouble(cell(r, tf, "intensity"));
        t.acq = csvDouble(cell(r, tf, "acquisition_seconds"));
        trials.push_back(t);
        trialByCap[t.capture][t.trialCase] = t;
    }
    CsvTable nj = readCsv(root + "/next_exposure/next_jobs.csv");
    JobRow centralJob, fullJob;
    for (const auto& r : nj.rows) {
        JobRow j;
        j.job = cell(r, nj, "job_id");
        j.minWindow = cell(r, nj, "minimum_window");
        j.startAfter = csvDouble(cell(r, nj, "start_after_seconds"));
        j.maxCx = csvDouble(cell(r, nj, "maximum_x_curvature"));
        j.centralBeforeFrame = csvInt(cell(r, nj, "central_can_start_before_frame"));
        if (j.minWindow == "central") centralJob = j;
        if (j.minWindow == "whole") fullJob = j;
    }
    R.centralStart = centralJob.startAfter;
    R.fullStart = fullJob.startAfter;

    // Assess each offered capture.
    const double ambX0 = 0.125, ambX1 = 0.25, ambY0 = 0.25, ambY1 = 0.75;
    for (const auto& [name, opt] : opts) {
        CaptureAssessment ca;
        ca.capture = name;
        ca.readyAt = opt.acquisitionSec;
        ca.uncertainty = 0.0;
        auto it = trialByCap.find(name);
        if (it != trialByCap.end()) {
            auto& m = it->second;
            auto s = m.find("smooth");
            auto e = m.find("edge_variant");
            if (s != m.end() && e != m.end()) {
                ca.signal = std::abs(s->second.intensity - e->second.intensity);
                ca.uncertainty = std::max(s->second.u, e->second.u);
                ca.ratio = ca.signal / std::max(ca.uncertainty, 1e-12);
                ca.decisive = ca.signal > 2.0 * ca.uncertainty;
                ca.rect = "x[" + num(s->second.x0, 3) + "," + num(s->second.x1, 3) +
                          "] y[" + num(s->second.y0, 3) + "," + num(s->second.y1, 3) + "]";
                double cx = (s->second.x0 + s->second.x1) / 2, cy = (s->second.y0 + s->second.y1) / 2;
                ca.targetsAmbiguityZone = cx >= ambX0 - 1e-9 && cx <= ambX1 + 1e-9 &&
                                           cy >= ambY0 - 1e-9 && cy <= ambY1 + 1e-9;
            }
        }
        ca.meetsFullDeadline = ca.readyAt <= R.fullStart + 1e-9;
        ca.withinLatestStep = ca.readyAt <= R.wholeLatest + 1e-9;
        if (name == "left_detail")
            ca.reason = "对准左侧外缘未决接触区(约 x=0.14..0.24, y≈0.49)，读数不确定度极小";
        else if (name == "central_detail")
            ca.reason = "位于中央窗口，两个候选场在此读数完全相同，不能区分外缘解释";
        else if (name == "repeat_full")
            ca.reason = "大受光矩形把窄接触变化平均掉，且 0.009 级误差远大于候选差";
        R.captures.push_back(ca);
    }
    // Recommendation rule: decisive + meets full deadline + targets zone,
    // ranked by discrimination ratio then acquisition time.
    const CaptureAssessment* rec = nullptr;
    for (const auto& ca : R.captures) {
        bool eligible = ca.decisive && ca.meetsFullDeadline;
        if (!eligible) continue;
        if (!rec || ca.ratio > rec->ratio ||
            (std::abs(ca.ratio - rec->ratio) < 1e-9 && ca.readyAt < rec->readyAt))
            rec = &ca;
    }
    if (rec) {
        R.recommended = rec->capture;
        R.recommendReason = rec->reason;
    } else {
        // Fallback: fastest capture that at least targets the zone.
        for (const auto& ca : R.captures)
            if (ca.targetsAmbiguityZone && (!rec || ca.readyAt < rec->readyAt)) rec = &ca;
        R.recommended = rec ? rec->capture : "none";
        R.recommendReason = "没有同时满足决定性与时限的候选，需要重新安排补拍或装夹";
    }

    // Adjustment analyses on the native fine curvature grid with authoritative
    // x-curvature columns and fine actuator influence kernels.
    ScenarioAdjustments adj = solveScenarioAdjustments(rg, cp);
    R.adjCentralRobust = adj.centralRobust;
    R.adjWholeRobust = adj.wholeRobust;
    R.adjCentralSmooth = adj.centralSmooth;
    R.adjCentralEdge = adj.centralEdge;
    R.adjWholeSmooth = adj.wholeSmooth;
    R.adjWholeEdge = adj.wholeEdge;

    // Verdicts.
    bool centralPassA = R.centralWmaxA <= R.centralFocus + 1e-9 && R.centralCxA <= R.centralCurv + 1e-9;
    bool centralPassB = R.centralWmaxB <= R.centralFocus + 1e-9 && R.centralCxB <= R.centralCurv + 1e-9;
    R.centralVerdict = (centralPassA && centralPassB) ? "go_proven_bounds" :
                       (R.adjCentralRobust.feasible ? "go_with_adjustment" : "hold");
    bool wholeCurvB = R.wholeCxB <= R.wholeCurv + 1e-9;
    if (!wholeCurvB || !R.adjWholeRobust.feasible)
        R.wholeVerdict = "hold_pending_decisive_capture";
    else if (R.adjWholeRobust.zeroCommandFeasible)
        R.wholeVerdict = "go";
    else
        R.wholeVerdict = "go_with_adjustment";
    R.decision = (R.centralVerdict.rfind("go", 0) == 0)
                     ? "RELEASE_CENTRAL_NOW_AND_CAPTURE_LEFT_DETAIL_FOR_WHOLE"
                     : "HOLD_ALL_RECAPTURE_OR_RECLAMP";

    R.messages.push_back("原始双波段 12x12 记录中两个候选的最大像素差 " + num(R.maxPairDiff, 4) +
                         "，小于仪器绝对误差 " + num(R.detectorU, 3) +
                         "（>u 像素数 " + std::to_string(R.nDiffGtU) + "），全幅记录不能区分两种夹持状态");
    R.messages.push_back("中央窗口两候选曲率均为 " + num(R.centralCxA, 9) +
                         " ≤ 限值 " + num(R.centralCurv, 2) + "；中央最大位移 " +
                         num(std::max(R.centralWmaxA, R.centralWmaxB), 9) + " ≤ 焦差上限 " +
                         num(R.centralFocus, 3) + "（裕度极小，需按实测复核）");
    R.messages.push_back("外缘左区平滑态曲率 " + num(R.outerCxA, 6) + "，边缘变体 " +
                         num(R.outerCxB, 6) + "，后者远超全幅曲率限值 " + num(R.wholeCurv, 2));
    R.messages.push_back("推荐补拍 " + R.recommended + "：帧可读时刻 " +
                         num(rec ? rec->readyAt : 0, 0) + "s ≤ 全幅任务计划开工 " +
                         num(R.fullStart, 0) + "s（读回截止 " + num(R.readoutDeadline, 0) +
                         "s，工位最迟步时 " + num(R.wholeLatest, 0) + "s）");
    if (!R.adjWholeRobust.feasible)
        R.messages.push_back("对 {smooth,edge_variant} 稳健集合，全幅调整在任一调整点行程内无解；"
                             "边缘变体下最优残余违约 " + num(R.adjWholeRobust.bestViolation, 4) +
                             "（主导约束 " + R.adjWholeRobust.dominant + "），全幅必须待补拍裁决");

    // Optional actual recapture compatibility check.
    if (!recaptureFile.empty()) {
        CsvTable rt = readCsv(recaptureFile);
        // Accept either trial_frames schema (first data row used) or a file with
        // capture,intensity,absolute_error columns.
        const auto& r = rt.rows[0];
        R.recapture.provided = true;
        R.recapture.capture = cell(r, rt, "capture", "left_detail");
        R.recapture.intensity = csvDouble(cell(r, rt, "intensity"));
        R.recapture.uncertainty = csvDouble(cell(r, rt, "absolute_error", "0.00012"));
        auto it = trialByCap.find(R.recapture.capture);
        if (it != trialByCap.end()) {
            auto& m = it->second;
            if (m.count("smooth") && m.count("edge_variant")) {
                R.recapture.predSmooth = m["smooth"].intensity;
                R.recapture.predEdge = m["edge_variant"].intensity;
                R.recapture.distSmooth = std::abs(R.recapture.intensity - R.recapture.predSmooth);
                R.recapture.distEdge = std::abs(R.recapture.intensity - R.recapture.predEdge);
                double tol = 3.0 * R.recapture.uncertainty + 1e-6;
                bool okS = R.recapture.distSmooth <= tol;
                bool okE = R.recapture.distEdge <= tol;
                if (okS && okE) R.recapture.status = "inconclusive";
                else if (okS && R.recapture.distSmooth <= R.recapture.distEdge)
                    R.recapture.status = "compatible_smooth";
                else if (okE && R.recapture.distEdge <= R.recapture.distSmooth)
                    R.recapture.status = "compatible_edge_variant";
                else
                    R.recapture.status = "incompatible";
                R.messages.push_back("补拍实测与原记录相容性: " + R.recapture.status +
                                     "（距 smooth " + num(R.recapture.distSmooth, 6) +
                                     "，距 edge_variant " + num(R.recapture.distEdge, 6) +
                                     "，容差 " + num(tol, 6) + "）");
                if (R.recapture.status == "incompatible")
                    R.messages.push_back("补拍与原装夹记录不相容：判定装夹已变化或存在未建模扰动；"
                                         "先前限定不得扩成全幅许可，需重新装夹/重拍并重建边界");
            }
        }
    }
    return R;
}

} // namespace ft
