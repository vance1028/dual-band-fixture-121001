#pragma once
#include "plate.hpp"
#include "optics.hpp"
#include <vector>
#include <string>
#include <map>
#include <cmath>
#include <limits>
#include <algorithm>
#include <iostream>

namespace ft {

struct Settings {
    double length = 1.0, width = 1.0, rigidity = 1.0;
    double ox0 = 0.125, ox1 = 0.875, oy0 = 0.125, oy1 = 0.875;
};

struct Actuator {
    std::string name;
    double x = 0, y = 0;
    double smin = -0.01, smax = 0.01;
};

struct StationLine {
    std::string line, window;
    int extent = 12;
    double minFocus = 0.007;
    double maxCurvature = 0.55;
    int latestStepSec = 28;
};

struct CasePackage {
    std::string dir;
    Settings settings;
    std::vector<Actuator> actuators;
    std::vector<StationLine> lines;
    FrameSet frames;
    std::map<std::string, std::pair<double, double>> fixtureLimits; // property -> (lower,upper)
};

inline CasePackage loadCasePackage(const std::string& dir) {
    CasePackage cp;
    cp.dir = dir;
    auto sm = readWideMap(dir + "/settings.csv");
    cp.settings.length = csvDouble(sm.at("plate_length"));
    cp.settings.width = csvDouble(sm.at("plate_width"));
    cp.settings.rigidity = csvDouble(sm.at("bending_rigidity"));
    cp.settings.ox0 = csvDouble(sm.at("opening_min_x"));
    cp.settings.ox1 = csvDouble(sm.at("opening_max_x"));
    cp.settings.oy0 = csvDouble(sm.at("opening_min_y"));
    cp.settings.oy1 = csvDouble(sm.at("opening_max_y"));

    CsvTable at = readCsv(dir + "/actuators.csv");
    for (const auto& r : at.rows) {
        Actuator a;
        a.name = cell(r, at, "station");
        a.x = csvDouble(cell(r, at, "x"));
        a.y = csvDouble(cell(r, at, "y"));
        a.smin = csvDouble(cell(r, at, "stroke_min"));
        a.smax = csvDouble(cell(r, at, "stroke_max"));
        cp.actuators.push_back(a);
    }
    CsvTable sl = readCsv(dir + "/station_limits.csv");
    for (const auto& r : sl.rows) {
        StationLine l;
        l.line = cell(r, sl, "line");
        l.window = cell(r, sl, "window");
        l.extent = csvInt(cell(r, sl, "observed_extent"));
        l.minFocus = csvDouble(cell(r, sl, "min_focus"));
        l.maxCurvature = csvDouble(cell(r, sl, "max_curvature"));
        l.latestStepSec = csvInt(cell(r, sl, "latest_step_sec"));
        cp.lines.push_back(l);
    }
    cp.frames = loadFrames(dir + "/detectors.csv", dir + "/frames.csv");
    if (std::ifstream(dir + "/fixture_limits.csv").good()) {
        CsvTable fl = readCsv(dir + "/fixture_limits.csv");
        for (const auto& r : fl.rows) {
            std::string p = cell(r, fl, "property");
            double lo = csvDouble(cell(r, fl, "lower"));
            double hi = csvDouble(cell(r, fl, "upper"));
            cp.fixtureLimits[p] = {lo, hi};
        }
    }
    return cp;
}

// Resolve a station window name to a physical rectangle. "whole" uses the
// settings opening; "central" is the middle `extent` columns/rows of the
// acquisition grid defined by the pixel coverage rectangles.
struct WindowRect { double x0, x1, y0, y1; std::string source; };

inline WindowRect resolveWindowRect(const CasePackage& cp, const std::string& window) {
    WindowRect wr;
    if (window == "whole") {
        wr = {cp.settings.ox0, cp.settings.ox1, cp.settings.oy0, cp.settings.oy1,
              "settings opening"};
        return wr;
    }
    if (window == "central") {
        const StationLine* line = nullptr;
        for (const auto& l : cp.lines) if (l.window == "central") line = &l;
        int extent = line ? line->extent : 8;
        // unique column rectangles ordered by column index
        std::map<int, std::pair<double,double>> colX;
        std::map<int, std::pair<double,double>> rowY;
        for (const auto& p : cp.frames.pixels) {
            colX[p.column] = {p.x0, p.x1};
            rowY[p.row] = {p.y0, p.y1};
        }
        int ncol = colX.empty() ? 12 : colX.rbegin()->first + 1;
        int nrow = rowY.empty() ? 12 : rowY.rbegin()->first + 1;
        int startC = std::max(0, (ncol - extent) / 2);
        int startR = std::max(0, (nrow - extent) / 2);
        auto itC0 = colX.find(startC);
        auto itC1 = colX.find(startC + extent - 1);
        auto itR0 = rowY.find(startR);
        auto itR1 = rowY.find(startR + extent - 1);
        if (itC0 == colX.end() || itC1 == colX.end() || itR0 == rowY.end() || itR1 == rowY.end())
            throw std::runtime_error("无法从像素覆盖范围推导 central 窗口");
        wr = {itC0->second.first, itC1->second.second, itR0->second.first, itR1->second.second,
              "middle " + std::to_string(extent) + " columns/rows"};
        return wr;
    }
    throw std::runtime_error("未知窗口: " + window);
}

struct StateField {
    std::string label;
    std::vector<double> w;
    std::vector<double> cx;
    std::vector<double> cy;
};

struct AdjustmentResult {
    std::string window;
    bool feasible = false;
    int gridPerAxis = 25;
    double gridStep = 0.0;
    std::vector<double> rangeLo;   // projected admissible interval per actuator (grid)
    std::vector<double> rangeHi;
    std::vector<double> recommended;
    double recommendedUtilization = 0.0;
    double bestViolation = 0.0;    // min over commands of max constraint excess
    std::vector<double> bestCmd;
    std::string dominant;          // dominating violating constraint when infeasible
    std::size_t feasibleGridPoints = 0;
    bool zeroCommandFeasible = false;
};

class AdjustmentEngine {
public:
    PlateGrid g;
    std::vector<Actuator> acts;
    std::vector<std::vector<double>> kernels; // [act][node]
    explicit AdjustmentEngine(int N, const std::vector<Actuator>& a, double D = 1.0)
        : g(N), acts(a) {
        for (const auto& ac : acts) kernels.push_back(actuatorKernel(g, ac.x, ac.y, D));
    }

    AdjustmentResult solve(const std::string& winName, const WindowRect& wr,
                           const std::vector<StateField>& states,
                           double focusLim, double curvXLim, double curvYLim,
                           int gridPerAxis = 25, bool checkCy = true) {
        AdjustmentResult res;
        res.window = winName;
        res.gridPerAxis = gridPerAxis;
        int K = static_cast<int>(acts.size());
        res.rangeLo.assign(K, std::numeric_limits<double>::infinity());
        res.rangeHi.assign(K, -std::numeric_limits<double>::infinity());
        res.recommended.assign(K, 0.0);
        res.bestCmd.assign(K, 0.0);
        std::vector<char> mask = regionMask(g, wr.x0, wr.x1, wr.y0, wr.y1);
        std::vector<int> nodes;
        for (std::size_t k = 0; k < mask.size(); ++k) if (mask[k]) nodes.push_back(static_cast<int>(k));

        // Windowed base/kernel arrays per state.
        struct WinData {
            std::string label;
            std::vector<double> w0, cx0, cy0;
            std::vector<std::vector<double>> gw, gcx, gcy;
        };
        std::vector<WinData> wd(states.size());
        for (std::size_t s = 0; s < states.size(); ++s) {
            const StateField& st = states[s];
            std::vector<double> cx = st.cx.empty() ? curvatureX(g, st.w) : st.cx;
            std::vector<double> cy = st.cy.empty() ? curvatureY(g, st.w) : st.cy;
            wd[s].label = st.label;
            wd[s].w0.resize(nodes.size()); wd[s].cx0.resize(nodes.size()); wd[s].cy0.resize(nodes.size());
            for (std::size_t p = 0; p < nodes.size(); ++p) {
                int id = nodes[p];
                wd[s].w0[p] = st.w[id];
                wd[s].cx0[p] = cx[id];
                wd[s].cy0[p] = cy[id];
            }
            wd[s].gw.assign(K, std::vector<double>(nodes.size()));
            wd[s].gcx.assign(K, std::vector<double>(nodes.size()));
            wd[s].gcy.assign(K, std::vector<double>(nodes.size()));
            for (int k = 0; k < K; ++k) {
                std::vector<double> kcx = curvatureX(g, kernels[k]);
                std::vector<double> kcy = curvatureY(g, kernels[k]);
                for (std::size_t p = 0; p < nodes.size(); ++p) {
                    int id = nodes[p];
                    wd[s].gw[k][p] = kernels[k][id];
                    wd[s].gcx[k][p] = kcx[id];
                    wd[s].gcy[k][p] = kcy[id];
                }
            }
        }

        auto commandAt = [&](int gi, int k) {
            double lo = acts[k].smin, hi = acts[k].smax;
            return lo + (hi - lo) * (gi / static_cast<double>(gridPerAxis - 1));
        };
        res.gridStep = 0.0;
        for (int k = 0; k < K; ++k)
            res.gridStep = std::max(res.gridStep, (acts[k].smax - acts[k].smin) / (gridPerAxis - 1.0));

        // Full constraint evaluation for one command across all states/nodes.
        auto evaluateFull = [&](const std::vector<double>& c, double& violation,
                               double& util, std::string& dominant) {
            violation = 0.0; util = 0.0; dominant.clear();
            for (std::size_t s = 0; s < wd.size(); ++s) {
                for (std::size_t p = 0; p < nodes.size(); ++p) {
                    double wv = wd[s].w0[p], xv = wd[s].cx0[p], yv = wd[s].cy0[p];
                    for (int k = 0; k < K; ++k) {
                        wv += c[k] * wd[s].gw[k][p];
                        xv += c[k] * wd[s].gcx[k][p];
                        yv += c[k] * wd[s].gcy[k][p];
                    }
                    double uw = std::abs(wv) / focusLim;
                    double ux = std::abs(xv) / curvXLim;
                    double uy = checkCy ? std::abs(yv) / curvYLim : 0.0;
                    util = std::max(util, std::max(uw, std::max(ux, uy)));
                    auto excess = [&](double val, double lim, const char* metric) {
                        double e = std::max(0.0, std::abs(val) - lim);
                        if (e > violation) {
                            violation = e;
                            dominant = wd[s].label + ":" + metric +
                                       "@node" + std::to_string(nodes[p]);
                        }
                    };
                    excess(wv, focusLim, "focus");
                    excess(xv, curvXLim, "Cx");
                    if (checkCy) excess(yv, curvYLim, "Cy");
                }
            }
        };

        // Early-exit feasibility scan over the 3D grid (K is 3 in this fixture;
        // support general K via mixed-radix enumeration).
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
            for (int k = 0; k < K; ++k) c[k] = commandAt(idx[k], k);

            // fast early-exit feasibility
            bool feasible = true;
            double viol = 0.0;
            for (std::size_t s = 0; s < wd.size() && feasible; ++s) {
                for (std::size_t p = 0; p < nodes.size() && feasible; ++p) {
                    double wv = wd[s].w0[p], xv = wd[s].cx0[p], yv = wd[s].cy0[p];
                    for (int k = 0; k < K; ++k) {
                        wv += c[k] * wd[s].gw[k][p];
                        xv += c[k] * wd[s].gcx[k][p];
                        yv += c[k] * wd[s].gcy[k][p];
                    }
                    if (std::abs(wv) > focusLim + tol || std::abs(xv) > curvXLim + tol ||
                        (checkCy && std::abs(yv) > curvYLim + tol)) {
                        feasible = false;
                        break;
                    }
                    viol = std::max(viol, std::max({std::abs(wv) - focusLim,
                                                    std::abs(xv) - curvXLim,
                                                    checkCy ? std::abs(yv) - curvYLim : 0.0}));
                }
            }
            if (feasible) {
                ++res.feasibleGridPoints;
                double util = 0.0, vv = 0.0; std::string dom;
                evaluateFull(c, vv, util, dom);
                for (int k = 0; k < K; ++k) {
                    res.rangeLo[k] = std::min(res.rangeLo[k], c[k]);
                    res.rangeHi[k] = std::max(res.rangeHi[k], c[k]);
                }
                if (util < bestUtilFeasible - 1e-12 ||
                    (std::abs(util - bestUtilFeasible) < 1e-12 &&
                     std::abs(c[0]) + std::abs(c[1]) + std::abs(c[2]) <
                         std::abs(bestFeasibleCmd[0]) + std::abs(bestFeasibleCmd[1]) +
                         std::abs(bestFeasibleCmd[2]))) {
                    bestUtilFeasible = util;
                    bestFeasibleCmd = c;
                }
            } else {
                double vv = 0.0, util = 0.0; std::string dom;
                evaluateFull(c, vv, util, dom);
                if (vv < bestV) { bestV = vv; bestC = c; }
            }
        }

        // Zero command check.
        {
            std::vector<double> zero(K, 0.0);
            double vv = 0.0, util = 0.0; std::string dom;
            evaluateFull(zero, vv, util, dom);
            res.zeroCommandFeasible = (vv <= tol);
        }

        if (res.feasibleGridPoints > 0) {
            res.feasible = true;
            res.recommended = bestFeasibleCmd;
            res.recommendedUtilization = bestUtilFeasible;
            // Local coordinate polish of the recommended command for margin.
            std::vector<double> c = bestFeasibleCmd;
            double util = bestUtilFeasible, vv = 0.0; std::string dom;
            evaluateFull(c, vv, util, dom);
            for (double step : {res.gridStep, res.gridStep / 2, res.gridStep / 4}) {
                bool improved = true;
                while (improved) {
                    improved = false;
                    for (int k = 0; k < K; ++k) {
                        for (int sign : {-1, +1}) {
                            std::vector<double> cn = c;
                            cn[k] = std::max(acts[k].smin, std::min(acts[k].smax, cn[k] + sign * step));
                            double un = 0.0, vn = 0.0; std::string dn;
                            evaluateFull(cn, vn, un, dn);
                            if (un < util - 1e-10) { c = cn; util = un; improved = true; }
                        }
                    }
                }
            }
            res.recommended = c;
            res.recommendedUtilization = util;
            return res;
        }

        // No grid-feasible command: refine the minimum-violation command with
        // deterministic multi-start coordinate descent.
        res.feasible = false;
        res.bestViolation = bestV;
        res.bestCmd = bestC;
        std::vector<std::vector<double>> starts;
        starts.push_back(std::vector<double>(K, 0.0));
        starts.push_back(bestC);
        for (int k = 0; k < K; ++k) {
            std::vector<double> c(K, 0.0);
            c[k] = acts[k].smax; starts.push_back(c);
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
                    for (int k = 0; k < K; ++k) {
                        for (int sign : {-1, +1}) {
                            std::vector<double> cn = c;
                            cn[k] = std::max(acts[k].smin, std::min(acts[k].smax, cn[k] + sign * step));
                            double vn = 0.0, un = 0.0; std::string dn;
                            evaluateFull(cn, vn, un, dn);
                            if (vn < vv - 1e-12) {
                                c = cn; vv = vn; util = un; improved = true;
                                if (!dn.empty()) dom = dn;
                            }
                        }
                    }
                }
            }
            if (vv < res.bestViolation) {
                res.bestViolation = vv; res.bestCmd = c;
                double u2 = 0.0; std::string d2;
                evaluateFull(c, vv, u2, d2);
                res.dominant = d2;
            }
        }
        if (res.dominant.empty()) {
            double vv = 0.0, util = 0.0;
            evaluateFull(res.bestCmd, vv, util, res.dominant);
        }
        return res;
    }
};

// Build StateFields for every ensemble member evaluated on the engine grid.
inline std::vector<StateField> ensembleStateFields(const InversionResult& ir, int N) {
    std::vector<StateField> states;
    PlateGrid g(N);
    for (const auto& m : ir.members) {
        ClampedBasis b(m.M);
        StateField sf;
        sf.label = m.tag;
        sf.w.assign(g.M * g.M, 0.0);
        sf.cx.assign(g.M * g.M, 0.0);
        sf.cy.assign(g.M * g.M, 0.0);
        for (int i = 0; i <= g.N; ++i) {
            double x = i * g.h;
            for (int j = 0; j <= g.N; ++j) {
                double y = j * g.h;
                sf.w[g.id(i, j)] = b.evalW(m.a, x, y);
                sf.cx[g.id(i, j)] = b.evalCx(m.a, x, y);
                sf.cy[g.id(i, j)] = b.evalCy(m.a, x, y);
            }
        }
        states.push_back(std::move(sf));
    }
    return states;
}

} // namespace ft
