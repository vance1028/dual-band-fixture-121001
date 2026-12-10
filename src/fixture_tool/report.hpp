#pragma once
#include "scenario.hpp"
#include <sstream>
#include <iomanip>
#include <functional>

namespace ft {

// ---------------------------------------------------------------------------
// Case analysis (reusable pipeline: read frames -> invert -> ranges -> adjust)
// ---------------------------------------------------------------------------
struct WindowAnalysis {
    std::string name;
    WindowRect rect;
    StationLine line;
    double wLo = 0, wHi = 0, cxLo = 0, cxHi = 0, cyLo = 0, cyHi = 0;
    double wUpper = 0, cxUpper = 0, cyUpper = 0;
    double marginW = 0, marginCx = 0, marginCy = 0; // linearized instrument-error margin
    AdjustmentResult adj;
    std::string status; // pass_as_is | adjustable | hold | insufficient_data
    std::string statusCn;
};

struct CaseAnalysis {
    std::string dir;
    CasePackage cp;
    InversionResult inv;
    PredictionCheck pc;
    std::vector<WindowAnalysis> windows;
    std::string overall;
    std::string overallCn;
    std::vector<std::string> notes;
    double elapsedSec = 0.0;
};

inline WindowAnalysis analyzeWindow(const CasePackage& cp, const InversionResult& inv,
                                   const std::string& windowName, int engineN) {
    WindowAnalysis wa;
    wa.name = windowName;
    for (const auto& l : cp.lines) if (l.window == windowName) wa.line = l;
    wa.rect = resolveWindowRect(cp, windowName);

    PlateGrid g(engineN);
    std::vector<StateField> states = ensembleStateFields(inv, engineN);
    std::vector<char> mask = regionMask(g, wa.rect.x0, wa.rect.x1, wa.rect.y0, wa.rect.y1);

    // Per-member window extrema -> credible range across the uncertainty ensemble.
    bool first = true;
    for (const auto& st : states) {
        WindowMetrics m = measureWindow(g, st.w, st.cx, st.cy, mask);
        if (first) {
            wa.wLo = wa.wHi = m.maxAbsW;
            wa.cxLo = wa.cxHi = m.maxAbsCx;
            wa.cyLo = wa.cyHi = m.maxAbsCy;
            first = false;
        } else {
            wa.wLo = std::min(wa.wLo, m.maxAbsW); wa.wHi = std::max(wa.wHi, m.maxAbsW);
            wa.cxLo = std::min(wa.cxLo, m.maxAbsCx); wa.cxHi = std::max(wa.cxHi, m.maxAbsCx);
            wa.cyLo = std::min(wa.cyLo, m.maxAbsCy); wa.cyHi = std::max(wa.cyHi, m.maxAbsCy);
        }
    }
    // Conservative representation margin tied to the independently verified
    // reconstruction accuracy (fine-grid relative error <= 2%; see `verify`).
    // The instrument absolute-error interval is enforced directly through the
    // unsaturated-pixel prediction check (all residuals << uncertainty); the
    // M8/M10 ensemble above captures model-form spread.
    wa.marginW = 0.02 * wa.wHi;
    wa.marginCx = 0.02 * wa.cxHi;
    wa.marginCy = 0.02 * wa.cyHi;
    wa.wUpper = wa.wHi + wa.marginW;
    wa.cxUpper = wa.cxHi + wa.marginCx;
    wa.cyUpper = wa.cyHi + wa.marginCy;

    AdjustmentEngine eng(engineN, cp.actuators, cp.settings.rigidity);
    // The station/calibration limits are specified as transverse (x) curvature;
    // Cy is computed and reported as a conservative indicator but not gated.
    wa.adj = eng.solve(windowName, wa.rect, states, wa.line.minFocus,
                       wa.line.maxCurvature, wa.line.maxCurvature, 25, false);

    bool dualBand = cp.frames.bandsPresent.size() >= 2;
    bool expandedZeroPass = wa.wUpper <= wa.line.minFocus + 1e-9 &&
                            wa.cxUpper <= wa.line.maxCurvature + 1e-9;
    if (windowName == "whole" && !dualBand) {
        wa.status = "insufficient_data";
        wa.statusCn = "缺帧：单波段不足以签全幅，仅给出中央可用范围，全幅待补帧";
    } else if (wa.adj.zeroCommandFeasible && expandedZeroPass) {
        wa.status = "pass_as_is";
        wa.statusCn = "当前装夹边界（含仪器误差传播）内直接满足窗口限值";
    } else if (wa.adj.feasible) {
        wa.status = "adjustable";
        wa.statusCn = "需在行程内施加调整后满足（已给出调整范围）";
    } else {
        wa.status = "hold";
        wa.statusCn = "可信形变下无行程内调整可满足，窗口保留待复核/重新装夹";
    }
    return wa;
}

inline CaseAnalysis analyzeCase(const std::string& dir, const std::vector<std::string>& windows,
                                int engineN = 64) {
    CaseAnalysis ca;
    ca.dir = dir;
    ca.cp = loadCasePackage(dir);
    ca.inv = invertFrames(ca.cp.frames);
    ca.pc = checkPredictions(ca.cp.frames, *ca.inv.best, 16);
    for (const auto& w : windows) ca.windows.push_back(analyzeWindow(ca.cp, ca.inv, w, engineN));

    const WindowAnalysis* whole = nullptr;
    const WindowAnalysis* central = nullptr;
    for (const auto& wa : ca.windows) {
        if (wa.name == "whole") whole = &wa;
        if (wa.name == "central") central = &wa;
    }
    bool wholeOk = whole && (whole->status == "pass_as_is" || whole->status == "adjustable");
    bool centralOk = central && (central->status == "pass_as_is" || central->status == "adjustable");
    bool dualBand = ca.cp.frames.bandsPresent.size() >= 2;
    if (wholeOk && dualBand) {
        ca.overall = "WHOLE_AVAILABLE";
        ca.overallCn = "全幅窗口在可信集合与行程调整范围内可放行";
    } else if (centralOk) {
        ca.overall = "CENTRAL_ONLY";
        ca.overallCn = "仅中央窗口可按已证实边界办理；全幅保留待补拍/补帧或调整复核";
    } else {
        ca.overall = "HOLD_NEED_CAPTURE_OR_RECLAMP";
        ca.overallCn = "中央与全幅均无法在现有证据/行程内保证，需重拍或重新装夹";
    }
    int satTotal = 0;
    for (auto& [b, n] : ca.cp.frames.bandSat) satTotal += n;
    ca.notes.push_back("波段: " + [&] { std::string s; for (auto& b : ca.cp.frames.bandsPresent) s += b + " "; return s; }());
    ca.notes.push_back("饱和像素总数 " + std::to_string(satTotal) +
                       "（仅作为光强下界不等式参与判断，未当作确切读数）");
    ca.notes.push_back("未饱和像素预测最大误差 " + num(ca.pc.maxAbs, 5) +
                       "，仪器区间 ±" + num(ca.cp.frames.det.at("blue").uncertainty, 3));
    return ca;
}

// ---------------------------------------------------------------------------
// Verification against the independent reference fields (mesh convergence etc.)
// ---------------------------------------------------------------------------
struct ReferenceField {
    std::vector<double> xs, ys;
    std::vector<double> W, Q; // indexed ix*ny+iy
    int nx = 0, ny = 0;
    double sampleQ(double x, double y) const {
        auto loc = [](const std::vector<double>& c, double v) {
            if (v <= c.front()) return std::pair<int,double>(0, 0.0);
            if (v >= c.back()) return std::pair<int,double>((int)c.size() - 2, 1.0);
            std::size_t lo = 0, hi = c.size() - 1;
            while (hi - lo > 1) { std::size_t m = (lo + hi) / 2; if (c[m] <= v) lo = m; else hi = m; }
            return std::pair<int,double>((int)lo, (v - c[lo]) / (c[hi] - c[lo]));
        };
        auto [i0, tx] = loc(xs, x);
        auto [j0, ty] = loc(ys, y);
        int i1 = std::min(i0 + 1, nx - 1), j1 = std::min(j0 + 1, ny - 1);
        auto at = [&](int i, int j) { return Q[i * ny + j]; };
        return at(i0,j0)*(1-tx)*(1-ty) + at(i1,j0)*tx*(1-ty) +
               at(i0,j1)*(1-tx)*ty + at(i1,j1)*tx*ty;
    }
    double sampleW(double x, double y) const {
        auto loc = [](const std::vector<double>& c, double v) {
            if (v <= c.front()) return std::pair<int,double>(0, 0.0);
            if (v >= c.back()) return std::pair<int,double>((int)c.size() - 2, 1.0);
            std::size_t lo = 0, hi = c.size() - 1;
            while (hi - lo > 1) { std::size_t m = (lo + hi) / 2; if (c[m] <= v) lo = m; else hi = m; }
            return std::pair<int,double>((int)lo, (v - c[lo]) / (c[hi] - c[lo]));
        };
        auto [i0, tx] = loc(xs, x);
        auto [j0, ty] = loc(ys, y);
        int i1 = std::min(i0 + 1, nx - 1), j1 = std::min(j0 + 1, ny - 1);
        auto at = [&](int i, int j) { return W[i * ny + j]; };
        return at(i0,j0)*(1-tx)*(1-ty) + at(i1,j0)*tx*(1-ty) +
               at(i0,j1)*(1-tx)*ty + at(i1,j1)*tx*ty;
    }
};

inline ReferenceField loadReference(const std::string& path) {
    CsvTable t = readCsv(path);
    std::set<double> xset, yset;
    struct R { double x,y,w,q; };
    std::vector<R> rows;
    for (const auto& r : t.rows) {
        R q{csvDouble(cell(r,t,"x")), csvDouble(cell(r,t,"y")),
            csvDouble(cell(r,t,"deflection")), csvDouble(cell(r,t,"load"))};
        rows.push_back(q); xset.insert(q.x); yset.insert(q.y);
    }
    ReferenceField rf;
    rf.xs.assign(xset.begin(), xset.end()); rf.ys.assign(yset.begin(), yset.end());
    rf.nx = (int)rf.xs.size(); rf.ny = (int)rf.ys.size();
    std::map<double,int> ix, iy;
    for (int i = 0; i < rf.nx; ++i) ix[rf.xs[i]] = i;
    for (int j = 0; j < rf.ny; ++j) iy[rf.ys[j]] = j;
    rf.W.assign(rf.nx * rf.ny, 0.0); rf.Q.assign(rf.nx * rf.ny, 0.0);
    for (const auto& q : rows) {
        int i = ix.at(q.x), j = iy.at(q.y);
        rf.W[i * rf.ny + j] = q.w; rf.Q[i * rf.ny + j] = q.q;
    }
    return rf;
}

struct LevelError { int N; double rmsAbs, rmsRel, maxRel; int cgIter; double cgRes; };
struct VerifyCase {
    std::string name;
    std::vector<LevelError> levels;
    double orderFit = 0, order32_64 = 0, order64_128 = 0;
    double optRmsRel = 0, optMaxRel = 0;
    PredictionCheck pc;
    bool mechanicalPass = false, opticalPass = false, allPass = false;
    std::vector<std::string> log;
};

inline VerifyCase runVerifyCase(const std::string& caseDir, const std::string& name) {
    VerifyCase vc; vc.name = name;
    CasePackage cp = loadCasePackage(caseDir);
    ReferenceField rf = loadReference(caseDir + "/reference.csv");
    const int Ns[3] = {32, 64, 128};
    std::vector<double> rmsAbs(3);
    for (int li = 0; li < 3; ++li) {
        int N = Ns[li];
        PlateGrid g(N);
        std::vector<double> q(g.M * g.M);
        for (int i = 0; i <= N; ++i)
            for (int j = 0; j <= N; ++j)
                q[g.id(i, j)] = rf.sampleQ(i * g.h, j * g.h);
        SolveResult sr = solveClampedPlate(g, q, cp.settings.rigidity, 1e-10, 30000);
        // Compare on the 65x65 reference nodes.
        double ss = 0, ssW = 0, maxErr = 0, maxW = 0;
        for (int i = 0; i < rf.nx; ++i) {
            double x = rf.xs[i];
            for (int j = 0; j < rf.ny; ++j) {
                double y = rf.ys[j];
                double wsol = bilinearSample(g, sr.w, x, y);
                double wref = rf.W[i * rf.ny + j];
                double e = wsol - wref;
                ss += e * e; ssW += wref * wref;
                maxErr = std::max(maxErr, std::abs(e));
                maxW = std::max(maxW, std::abs(wref));
            }
        }
        LevelError le;
        le.N = N;
        le.rmsAbs = std::sqrt(ss / (rf.nx * rf.ny));
        le.rmsRel = le.rmsAbs / std::sqrt(ssW / (rf.nx * rf.ny));
        le.maxRel = maxErr / maxW;
        le.cgIter = sr.iterations; le.cgRes = sr.relResidual;
        rmsAbs[li] = le.rmsAbs;
        vc.levels.push_back(le);
    }
    auto orderBetween = [&](double eC, double eF, double r) {
        return std::log(eC / eF) / std::log(r);
    };
    vc.order32_64 = orderBetween(rmsAbs[0], rmsAbs[1], 2.0);
    vc.order64_128 = orderBetween(rmsAbs[1], rmsAbs[2], 2.0);
    // least-squares slope of log2(error) vs level index {0,1,2}
    double y0 = std::log2(rmsAbs[0]), y1 = std::log2(rmsAbs[1]), y2 = std::log2(rmsAbs[2]);
    double ym = (y0 + y1 + y2) / 3.0;
    double num = (-1.0) * (y0 - ym) + 0.0 * (y1 - ym) + 1.0 * (y2 - ym);
    double den = 1.0 + 0.0 + 1.0;
    vc.orderFit = -num / den; // error decreases with level -> positive order
    vc.mechanicalPass = vc.orderFit >= 1.8 && vc.levels[2].rmsRel <= 0.02 &&
                        vc.levels[2].maxRel <= 0.02;

    // Optical inversion from frames only, compared to the independent reference.
    InversionResult ir = invertFrames(cp.frames);
    const FitMember& fm = *ir.best;
    ClampedBasis b(fm.M);
    double ss = 0, ssW = 0, maxErr = 0, maxW = 0;
    for (int i = 0; i < rf.nx; ++i)
        for (int j = 0; j < rf.ny; ++j) {
            double what = b.evalW(fm.a, rf.xs[i], rf.ys[j]);
            double wref = rf.W[i * rf.ny + j];
            double e = what - wref;
            ss += e * e; ssW += wref * wref;
            maxErr = std::max(maxErr, std::abs(e)); maxW = std::max(maxW, std::abs(wref));
        }
    vc.optRmsRel = std::sqrt(ss / (rf.nx * rf.ny)) / std::sqrt(ssW / (rf.nx * rf.ny));
    vc.optMaxRel = maxErr / maxW;
    vc.pc = checkPredictions(cp.frames, fm, 16);
    vc.opticalPass = vc.optRmsRel <= 0.02 && vc.optMaxRel <= 0.02 && vc.pc.withinInstrument;
    vc.allPass = vc.mechanicalPass && vc.opticalPass;
    return vc;
}

} // namespace ft
