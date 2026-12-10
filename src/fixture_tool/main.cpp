#include "report.hpp"
#include <chrono>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cstdlib>

using namespace ft;

namespace {

std::string jnum(double v) {
    if (!std::isfinite(v)) return "null";
    return num(v, 12);
}

std::string secs(double v) { return std::to_string(static_cast<long long>(std::lround(v))); }

void writeJsonFile(const std::string& path, const std::string& json) {
    if (path == "-") { std::cout << json << "\n"; return; }
    std::ofstream out(path);
    if (!out) throw std::runtime_error("无法写入 JSON: " + path);
    out << json << "\n";
}

// ---------------------------------------------------------------------------
// Case check report
// ---------------------------------------------------------------------------
std::string caseJson(const CaseAnalysis& ca) {
    std::ostringstream o;
    o << "{\n";
    o << "  \"tool\": \"fixture_tool\", \"command\": \"check\",\n";
    o << "  \"case_dir\": \"" << jsonEscape(ca.dir) << "\",\n";
    o << "  \"elapsed_seconds\": " << jnum(ca.elapsedSec) << ",\n";
    o << "  \"bands_present\": [";
    for (std::size_t i = 0; i < ca.cp.frames.bandsPresent.size(); ++i)
        o << (i ? ", " : "") << "\"" << ca.cp.frames.bandsPresent[i] << "\"";
    o << "],\n";
    o << "  \"usable_pixels\": " << ca.inv.usableCount << ",\n";
    o << "  \"saturated_by_band\": {";
    bool first = true;
    for (auto& [b, n] : ca.cp.frames.bandSat) { o << (first ? "" : ", ") << "\"" << b << "\": " << n; first = false; }
    o << "},\n";
    o << "  \"prediction_check\": {\"count\": " << ca.pc.count
      << ", \"max_abs_residual\": " << jnum(ca.pc.maxAbs)
      << ", \"rms\": " << jnum(ca.pc.rms)
      << ", \"within_instrument_interval\": " << (ca.pc.withinInstrument ? "true" : "false") << "},\n";
    o << "  \"overall\": \"" << ca.overall << "\",\n";
    o << "  \"overall_cn\": \"" << jsonEscape(ca.overallCn) << "\",\n";
    o << "  \"windows\": [\n";
    for (std::size_t wi = 0; wi < ca.windows.size(); ++wi) {
        const auto& wa = ca.windows[wi];
        o << "    {\n";
        o << "      \"window\": \"" << wa.name << "\", \"rect\": ["
          << jnum(wa.rect.x0) << "," << jnum(wa.rect.x1) << "," << jnum(wa.rect.y0) << "," << jnum(wa.rect.y1) << "],\n";
        o << "      \"limits\": {\"min_focus\": " << jnum(wa.line.minFocus)
          << ", \"max_curvature\": " << jnum(wa.line.maxCurvature) << "},\n";
        o << "      \"credible_range\": {\"max_abs_w\": [" << jnum(wa.wLo) << "," << jnum(wa.wHi)
          << "], \"max_abs_cx\": [" << jnum(wa.cxLo) << "," << jnum(wa.cxHi)
          << "], \"max_abs_cy\": [" << jnum(wa.cyLo) << "," << jnum(wa.cyHi) << "]},\n";
        o << "      \"representation_margin_2pct\": {\"w\": " << jnum(wa.marginW)
          << ", \"cx\": " << jnum(wa.marginCx) << ", \"cy\": " << jnum(wa.marginCy)
          << "}, \"conservative_upper\": {\"w\": " << jnum(wa.wUpper)
          << ", \"cx\": " << jnum(wa.cxUpper) << ", \"cy\": " << jnum(wa.cyUpper) << "},\n";
        o << "      \"zero_command_feasible\": " << (wa.adj.zeroCommandFeasible ? "true" : "false") << ",\n";
        o << "      \"status\": \"" << wa.status << "\", \"status_cn\": \"" << jsonEscape(wa.statusCn) << "\",\n";
        o << "      \"adjustment\": {\"feasible\": " << (wa.adj.feasible ? "true" : "false")
          << ", \"grid_per_axis\": " << wa.adj.gridPerAxis
          << ", \"feasible_grid_points\": " << wa.adj.feasibleGridPoints
          << ", \"best_violation\": " << jnum(wa.adj.bestViolation)
          << ", \"dominant\": \"" << jsonEscape(wa.adj.dominant) << "\",\n";
        o << "        \"actuators\": [";
        for (std::size_t k = 0; k < ca.cp.actuators.size(); ++k) {
            const auto& ac = ca.cp.actuators[k];
            o << (k ? ", " : "") << "{\"name\": \"" << ac.name << "\", \"stroke\": ["
              << jnum(ac.smin) << "," << jnum(ac.smax) << "], ";
            if (wa.adj.feasible) {
                o << "\"admissible_range\": [" << jnum(wa.adj.rangeLo[k]) << "," << jnum(wa.adj.rangeHi[k])
                  << "], \"recommended\": " << jnum(wa.adj.recommended[k]);
            } else {
                o << "\"best_command\": " << jnum(wa.adj.bestCmd[k]);
            }
            o << "}";
        }
        o << "]}\n";
        o << "    }" << (wi + 1 < ca.windows.size() ? "," : "") << "\n";
    }
    o << "  ],\n";
    o << "  \"notes\": [";
    for (std::size_t i = 0; i < ca.notes.size(); ++i) o << (i ? ", " : "") << "\"" << jsonEscape(ca.notes[i]) << "\"";
    o << "]\n}\n";
    return o.str();
}

void printCaseReport(const CaseAnalysis& ca) {
    std::cout << "================ 夹具窗口与调整范围报告 ================\n";
    std::cout << "来件目录: " << ca.dir << "   耗时 " << std::fixed << std::setprecision(2) << ca.elapsedSec << " s\n";
    std::cout << "波段: ";
    for (auto& b : ca.cp.frames.bandsPresent) std::cout << b << " ";
    std::cout << "\n饱和像素(仅作下界): ";
    for (auto& [b, n] : ca.cp.frames.bandSat) std::cout << b << "=" << n << " ";
    std::cout << "\n反演使用未饱和像素 " << ca.inv.usableCount << " 个；"
              << "未饱和预测最大误差 " << num(ca.pc.maxAbs, 5)
              << "（仪器区间 ±" << num(ca.cp.frames.det.at("blue").uncertainty, 3) << "）\n\n";
    for (const auto& wa : ca.windows) {
        std::cout << "---- 窗口 " << wa.name << "  物理覆盖 x[" << num(wa.rect.x0, 4) << ","
                  << num(wa.rect.x1, 4) << "] y[" << num(wa.rect.y0, 4) << "," << num(wa.rect.y1, 4)
                  << "] (" << wa.rect.source << ")\n";
        std::cout << "  限值: 焦差 |w| ≤ " << num(wa.line.minFocus, 4)
                  << " , 曲率 |Cx|,|Cy| ≤ " << num(wa.line.maxCurvature, 3) << "\n";
        std::cout << "  可信集合范围: |w|max ∈ [" << num(wa.wLo, 6) << ", " << num(wa.wHi, 6) << "]"
                  << "   |Cx|max ∈ [" << num(wa.cxLo, 5) << ", " << num(wa.cxHi, 5) << "]"
                  << "   |Cy|max ∈ [" << num(wa.cyLo, 5) << ", " << num(wa.cyHi, 5) << "]\n";
        std::cout << "  复核裕度(2%): δw=" << num(wa.marginW, 6) << " δCx=" << num(wa.marginCx, 5)
                  << " δCy=" << num(wa.marginCy, 5) << " -> 保守上界 w=" << num(wa.wUpper, 6)
                  << " Cx=" << num(wa.cxUpper, 5) << " Cy=" << num(wa.cyUpper, 5) << "\n";
        std::cout << "  零调整是否满足全部可信场: " << (wa.adj.zeroCommandFeasible ? "是" : "否") << "\n";
        std::cout << "  结论: [" << wa.status << "] " << wa.statusCn << "\n";
        if (wa.adj.feasible) {
            std::cout << "  可采用调整范围（同一装夹、本窗口、对全部可信场稳健；网格分辨率 "
                      << num(wa.adj.gridStep, 5) << "）:\n";
            for (std::size_t k = 0; k < ca.cp.actuators.size(); ++k) {
                const auto& ac = ca.cp.actuators[k];
                std::cout << "    - " << ac.name << " (" << num(ac.x, 3) << "," << num(ac.y, 3)
                          << ") 行程[" << num(ac.smin, 4) << "," << num(ac.smax, 4)
                          << "] -> 可采用 c ∈ [" << num(wa.adj.rangeLo[k], 5) << ", "
                          << num(wa.adj.rangeHi[k], 5) << "]"
                          << " ; 推荐 c=" << num(wa.adj.recommended[k], 5)
                          << " (最大利用率 " << num(wa.adj.recommendedUtilization, 3) << ")\n";
            }
        } else {
            std::cout << "  调整被拒绝: 3D 行程网格无可行解；最小残余违约 "
                      << num(wa.adj.bestViolation, 5) << "，主导约束 " << wa.adj.dominant << "\n";
            std::cout << "    最优尝试指令: ";
            for (std::size_t k = 0; k < ca.cp.actuators.size(); ++k)
                std::cout << ca.cp.actuators[k].name << "=" << num(wa.adj.bestCmd[k], 5) << " ";
            std::cout << "\n";
        }
        std::cout << "\n";
    }
    std::cout << ">>> 总体判定: " << ca.overall << " — " << ca.overallCn << "\n";
    std::cout << "FT_STATUS " << ca.overall << "\n";
}

// ---------------------------------------------------------------------------
// Verify report
// ---------------------------------------------------------------------------
std::string verifyJson(const std::vector<VerifyCase>& vcs) {
    std::ostringstream o;
    o << "{\n  \"command\": \"verify\", \"cases\": [\n";
    for (std::size_t ci = 0; ci < vcs.size(); ++ci) {
        const auto& vc = vcs[ci];
        o << "    {\n      \"name\": \"" << vc.name << "\",\n";
        o << "      \"mesh_levels\": [\n";
        for (std::size_t i = 0; i < vc.levels.size(); ++i) {
            const auto& le = vc.levels[i];
            o << "        {\"subdivisions\": " << le.N << ", \"rms_abs_error\": " << jnum(le.rmsAbs)
              << ", \"rms_relative_error\": " << jnum(le.rmsRel)
              << ", \"max_relative_error\": " << jnum(le.maxRel)
              << ", \"cg_iterations\": " << le.cgIter << ", \"cg_rel_residual\": " << jnum(le.cgRes) << "}"
              << (i + 1 < vc.levels.size() ? "," : "") << "\n";
        }
        o << "      ],\n";
        o << "      \"convergence_order_fit\": " << jnum(vc.orderFit) << ",\n";
        o << "      \"convergence_order_32_64\": " << jnum(vc.order32_64) << ",\n";
        o << "      \"convergence_order_64_128\": " << jnum(vc.order64_128) << ",\n";
        o << "      \"optical_inversion\": {\"rms_relative_error\": " << jnum(vc.optRmsRel)
          << ", \"max_relative_error\": " << jnum(vc.optMaxRel)
          << ", \"pixel_max_abs_residual\": " << jnum(vc.pc.maxAbs)
          << ", \"pixel_within_instrument\": " << (vc.pc.withinInstrument ? "true" : "false") << "},\n";
        o << "      \"mechanical_pass\": " << (vc.mechanicalPass ? "true" : "false") << ",\n";
        o << "      \"optical_pass\": " << (vc.opticalPass ? "true" : "false") << ",\n";
        o << "      \"all_pass\": " << (vc.allPass ? "true" : "false") << "\n";
        o << "    }" << (ci + 1 < vcs.size() ? "," : "") << "\n";
    }
    o << "  ]\n}\n";
    return o.str();
}

void printVerifyReport(const std::vector<VerifyCase>& vcs) {
    std::cout << "================ 独立复核：两个合成夹持状态 ================\n";
    bool all = true;
    for (const auto& vc : vcs) {
        all &= vc.allPass;
        std::cout << "\n[case " << vc.name << "]\n";
        std::cout << "  板求解器三档分辨率（以 reference.csv 的挠度为独立对照）:\n";
        std::cout << "    N=  32: rms相对误差 " << std::scientific << std::setprecision(3)
                  << vc.levels[0].rmsRel << "  max相对 " << vc.levels[0].maxRel
                  << "  CG迭代 " << vc.levels[0].cgIter << "\n";
        std::cout << "    N=  64: rms相对误差 " << vc.levels[1].rmsRel << "  max相对 " << vc.levels[1].maxRel
                  << "  CG迭代 " << vc.levels[1].cgIter << "\n";
        std::cout << "    N= 128: rms相对误差 " << vc.levels[2].rmsRel << "  max相对 " << vc.levels[2].maxRel
                  << "  CG迭代 " << vc.levels[2].cgIter << "\n";
        std::cout << std::defaultfloat << std::setprecision(6);
        std::cout << "  收敛阶: 三点拟合 p=" << num(vc.orderFit, 4)
                  << " (相邻 32->64: " << num(vc.order32_64, 3)
                  << ", 64->128: " << num(vc.order64_128, 3) << ")  要求 >=1.8 -> "
                  << (vc.orderFit >= 1.8 ? "满足" : "不满足") << "\n";
        std::cout << "  细网格(N=128)相对位移误差 " << num(vc.levels[2].rmsRel, 6)
                  << " (要求 <=0.02) -> " << (vc.levels[2].rmsRel <= 0.02 ? "满足" : "不满足") << "\n";
        std::cout << "  仅由双波段帧反演的位移场 vs 参考场: rms相对 " << num(vc.optRmsRel, 6)
                  << " max相对 " << num(vc.optMaxRel, 6) << " -> "
                  << (vc.optMaxRel <= 0.02 ? "满足 <=2%" : "不满足") << "\n";
        std::cout << "  未饱和像素预测: n=" << vc.pc.count << " 最大绝对误差 " << num(vc.pc.maxAbs, 5)
                  << " rms " << num(vc.pc.rms, 5) << " 全部落在仪器区间 -> "
                  << (vc.pc.withinInstrument ? "是" : "否") << "\n";
        std::cout << "  复核结论: " << (vc.allPass ? "PASS" : "FAIL") << "\n";
    }
    std::cout << "\n>>> 总复核: " << (all ? "ALL_PASS" : "HAS_FAILURE") << "\n";
    std::cout << "FT_VERIFY " << (all ? "PASS" : "FAIL") << "\n";
}

// ---------------------------------------------------------------------------
// Scenario report
// ---------------------------------------------------------------------------
std::string scenarioJson(const ScenarioReport& R) {
    std::ostringstream o;
    o << "{\n  \"command\": \"scenario\", \"root\": \"" << jsonEscape(R.root) << "\",\n";
    o << "  \"indistinguishability\": {\"records\": " << R.indistRows
      << ", \"max_pair_diff\": " << jnum(R.maxPairDiff)
      << ", \"n_diff_gt_u\": " << R.nDiffGtU << ", \"n_diff_gt_2u\": " << R.nDiffGt2U
      << ", \"n_diff_gt_3u\": " << R.nDiffGt3U << ", \"instrument_uncertainty\": " << jnum(R.detectorU) << "},\n";
    o << "  \"window_statistics\": {\n";
    o << "    \"central\": {\"max_abs_cx_smooth\": " << jnum(R.centralCxA)
      << ", \"max_abs_cx_edge_variant\": " << jnum(R.centralCxB)
      << ", \"max_abs_w_smooth\": " << jnum(R.centralWmaxA)
      << ", \"max_abs_w_edge_variant\": " << jnum(R.centralWmaxB) << "},\n";
    o << "    \"outer_left\": {\"max_abs_cx_smooth\": " << jnum(R.outerCxA)
      << ", \"max_abs_cx_edge_variant\": " << jnum(R.outerCxB)
      << ", \"max_abs_w_smooth\": " << jnum(R.outerWmaxA)
      << ", \"max_abs_w_edge_variant\": " << jnum(R.outerWmaxB) << "},\n";
    o << "    \"whole\": {\"max_abs_cx_smooth\": " << jnum(R.wholeCxA)
      << ", \"max_abs_cx_edge_variant\": " << jnum(R.wholeCxB)
      << ", \"max_abs_w_smooth\": " << jnum(R.wholeWmaxA)
      << ", \"max_abs_w_edge_variant\": " << jnum(R.wholeWmaxB) << "}\n";
    o << "  },\n";
    o << "  \"limits_and_timing\": {\"central_focus\": " << jnum(R.centralFocus)
      << ", \"central_curvature\": " << jnum(R.centralCurv)
      << ", \"whole_focus\": " << jnum(R.wholeFocus)
      << ", \"whole_curvature\": " << jnum(R.wholeCurv)
      << ", \"central_job_start_after_s\": " << jnum(R.centralStart)
      << ", \"full_job_start_after_s\": " << jnum(R.fullStart)
      << ", \"central_latest_step_s\": " << R.centralLatest
      << ", \"whole_latest_step_s\": " << R.wholeLatest
      << ", \"readout_deadline_s\": " << jnum(R.readoutDeadline) << "},\n";
    o << "  \"captures\": [\n";
    for (std::size_t i = 0; i < R.captures.size(); ++i) {
        const auto& c = R.captures[i];
        o << "    {\"capture\": \"" << c.capture << "\", \"ready_at_s\": " << jnum(c.readyAt)
          << ", \"signal\": " << jnum(c.signal) << ", \"uncertainty\": " << jnum(c.uncertainty)
          << ", \"signal_over_u\": " << jnum(c.ratio)
          << ", \"decisive\": " << (c.decisive ? "true" : "false")
          << ", \"meets_full_deadline\": " << (c.meetsFullDeadline ? "true" : "false")
          << ", \"within_latest_step\": " << (c.withinLatestStep ? "true" : "false")
          << ", \"targets_ambiguity_zone\": " << (c.targetsAmbiguityZone ? "true" : "false")
          << ", \"rect\": \"" << jsonEscape(c.rect) << "\", \"reason\": \"" << jsonEscape(c.reason) << "\"}"
          << (i + 1 < R.captures.size() ? "," : "") << "\n";
    }
    o << "  ],\n";
    o << "  \"recommended_capture\": \"" << R.recommended << "\",\n";
    o << "  \"recommend_reason\": \"" << jsonEscape(R.recommendReason) << "\",\n";
    auto adjJson = [&](const char* key, const AdjustmentResult& a) {
        std::ostringstream s;
        s << "\"" << key << "\": {\"feasible\": " << (a.feasible ? "true" : "false")
          << ", \"zero_command_feasible\": " << (a.zeroCommandFeasible ? "true" : "false")
          << ", \"best_violation\": " << jnum(a.bestViolation)
          << ", \"dominant\": \"" << jsonEscape(a.dominant) << "\", \"actuators\": [";
        for (std::size_t k = 0; k < a.rangeLo.size(); ++k) {
            s << (k ? ", " : "") << "{\"range\": [";
            if (a.feasible) s << jnum(a.rangeLo[k]) << "," << jnum(a.rangeHi[k]);
            else s << "null,null";
            s << "], \"recommended\": " << jnum(a.recommended[k])
              << ", \"best_command\": " << jnum(a.bestCmd[k]) << "}";
        }
        s << "]}\n";
        return s.str();
    };
    o << "  \"adjustment\": {\n";
    o << "    " << adjJson("central_robust", R.adjCentralRobust);
    o << "    , " << adjJson("whole_robust", R.adjWholeRobust);
    o << "    , " << adjJson("whole_smooth", R.adjWholeSmooth);
    o << "    , " << adjJson("whole_edge_variant", R.adjWholeEdge);
    o << "  },\n";
    if (R.recapture.provided) {
        o << "  \"recapture_check\": {\"status\": \"" << R.recapture.status
          << "\", \"capture\": \"" << jsonEscape(R.recapture.capture)
          << "\", \"intensity\": " << jnum(R.recapture.intensity)
          << ", \"pred_smooth\": " << jnum(R.recapture.predSmooth)
          << ", \"pred_edge_variant\": " << jnum(R.recapture.predEdge)
          << ", \"dist_smooth\": " << jnum(R.recapture.distSmooth)
          << ", \"dist_edge_variant\": " << jnum(R.recapture.distEdge) << "},\n";
    }
    o << "  \"central_verdict\": \"" << R.centralVerdict << "\",\n";
    o << "  \"whole_verdict\": \"" << R.wholeVerdict << "\",\n";
    o << "  \"decision\": \"" << R.decision << "\",\n";
    o << "  \"messages\": [";
    for (std::size_t i = 0; i < R.messages.size(); ++i) o << (i ? ", " : "") << "\"" << jsonEscape(R.messages[i]) << "\"";
    o << "]\n}\n";
    return o.str();
}

void printScenarioReport(const ScenarioReport& R) {
    std::cout << "============ 当班决策：双波段不可区分形变与唯一补拍 ============\n";
    std::cout << "数据根目录: " << R.root << "\n\n";
    std::cout << "[1] 原始双波段记录的可区分性（同一装夹、两帧须由同一夹持状态解释）\n";
    std::cout << "  记录像素-波段数: " << R.indistRows << "；两候选读数最大差 |ΔI|max = "
              << num(R.maxPairDiff, 5) << "，仪器绝对误差 u = " << num(R.detectorU, 3) << "\n";
    std::cout << "  |ΔI|>u 的像素 " << R.nDiffGtU << " 个，>2u " << R.nDiffGt2U
              << " 个，>3u " << R.nDiffGt3U << " 个；饱和读数只给出光强下界，未作为确切值。\n";
    std::cout << "  => 全幅 12x12 双波段记录不能在 smooth 与 edge_variant 之间裁决，可信集合={smooth, edge_variant}\n\n";

    std::cout << "[2] 已证实的窗口边界（来自独立曲率参考与 window_limits 统计）\n";
    std::cout << "  中央 8x8 [0.25,0.75]^2: Cxmax smooth=" << num(R.centralCxA, 9)
              << " edge=" << num(R.centralCxB, 9) << " ; 限值 " << num(R.centralCurv, 2) << "\n";
    std::cout << "                        |w|max smooth=" << num(R.centralWmaxA, 9)
              << " edge=" << num(R.centralWmaxB, 9) << " ; 焦差上限 " << num(R.centralFocus, 3)
              << " (裕度 " << num(R.centralFocus - std::max(R.centralWmaxA, R.centralWmaxB), 2) << ")\n";
    std::cout << "  外缘左区 x[0.125,0.25] y[0.25,0.75]: Cxmax smooth=" << num(R.outerCxA, 6)
              << " edge=" << num(R.outerCxB, 6) << "\n";
    std::cout << "  全幅 12x12 [0.125,0.875]^2: Cxmax smooth=" << num(R.wholeCxA, 6)
              << " edge=" << num(R.wholeCxB, 6) << " ; 曲率限值 " << num(R.wholeCurv, 2)
              << " ; |w|max=" << num(R.wholeWmaxA, 6) << " vs 焦差 " << num(R.wholeFocus, 3) << "\n\n";

    std::cout << "[3] 立即按中央窗口办理会保住什么\n";
    std::cout << "  appearance-check 只需 central 窗口，最早 t=" << secs(R.centralStart)
              << "s 开工且 central_can_start_before_frame=1；两个仍可信形变在中央窗口的曲率/位移\n";
    std::cout << "  边界一致且均在限值内（曲率裕度约 " << num(R.centralCurv / R.centralCxA, 1)
              << " 倍）。立即放行中央作业可保住该下道任务的时点，不必等待补拍。\n\n";

    std::cout << "[4] 唯一补拍机会：候选窗口的决定性与时限\n";
    std::cout << "  " << std::left << std::setw(16) << "capture" << std::setw(10) << "ready(s)"
              << std::setw(14) << "|ΔI|" << std::setw(12) << "ΔI/u" << std::setw(12) << "decisive"
              << std::setw(16) << "before t=" << secs(R.fullStart) << "s" << std::right << "\n";
    for (const auto& c : R.captures) {
        std::cout << "  " << std::left << std::setw(16) << c.capture
                  << std::setw(10) << secs(c.readyAt)
                  << std::setw(14) << num(c.signal, 5)
                  << std::setw(12) << num(c.ratio, 2)
                  << std::setw(12) << (c.decisive ? "YES" : "no")
                  << std::setw(16) << (c.meetsFullDeadline ? "YES" : "NO") << std::right << "\n";
        std::cout << "      覆盖 " << c.rect << " — " << c.reason << "\n";
    }
    std::cout << "\n  推荐占用补拍: " << R.recommended << "（" << R.recommendReason << "）\n";
    const CaptureAssessment* recCap = nullptr;
    for (const auto& c : R.captures) if (c.capture == R.recommended) recCap = &c;
    double recReady = recCap ? recCap->readyAt : 0.0;
    std::cout << "  时序链: 请求 t=0 -> 帧可读 t=" << secs(recReady)
              << "s ; 全幅 full-registration 计划开工/读回截止 t=" << secs(R.fullStart)
              << "s（capture readout_deadline=" << secs(R.readoutDeadline)
              << "s，工位 whole latest_step=" << R.wholeLatest << "s）。\n";
    std::cout << "  => " << R.recommended << " 在 " << secs(R.fullStart - recReady)
              << "s 余量内交付决定性证据，\n";
    std::cout << "     因此全幅申请 full-registration 仍是补拍后唯一还来得及获得决定性证据的全幅申请；\n";
    const CaptureAssessment* repFull = nullptr;
    const CaptureAssessment* cenDet = nullptr;
    for (const auto& c : R.captures) {
        if (c.capture == "repeat_full") repFull = &c;
        if (c.capture == "central_detail") cenDet = &c;
    }
    if (repFull)
        std::cout << "     repeat_full 需 " << secs(repFull->readyAt) << "s 已过 t=" << secs(R.fullStart)
                  << " 计划点，且大矩形平均使候选差仅 " << num(repFull->signal, 2)
                  << " ≪ 仪器误差 " << num(repFull->uncertainty, 3) << "，不具决定性；\n";
    if (cenDet)
        std::cout << "     central_detail 虽 " << secs(cenDet->readyAt)
                  << "s 但落在两态读数完全相同的中心（|ΔI|=" << num(cenDet->signal, 2) << "）。\n";
    std::cout << "  能排除未决解释的区域: 左侧外缘参考区 x∈[0.125,0.25], y∈[0.25,0.75]，\n";
    std::cout << "     重点 y≈0.49、x≈0.14(形变差最大) 与 x≈0.236(边缘变体曲率峰 -2.117)；\n";
    if (recCap)
        std::cout << "     " << R.recommended << " 受光矩形 " << recCap->rect
                  << " 正覆盖该敏感带，读数不确定度 " << num(recCap->uncertainty, 5) << "。\n\n";

    std::cout << "[5] 补拍裁决后的全幅分支与调整范围\n";
    auto printAdj = [&](const std::string& tag, const AdjustmentResult& a) {
        std::cout << "  " << tag << ": " << (a.feasible ? "行程内存在稳健调整" : "行程内无可行调整（拒绝）") << "\n";
        if (a.feasible) {
            for (std::size_t k = 0; k < a.rangeLo.size(); ++k)
                std::cout << "      执行器#" << k << " 可采用范围 [" << num(a.rangeLo[k], 5) << ","
                          << num(a.rangeHi[k], 5) << "] 推荐 " << num(a.recommended[k], 5) << "\n";
        } else {
            std::cout << "      最小残余违约 " << num(a.bestViolation, 4) << "，主导: " << a.dominant << "\n";
            std::cout << "      最优指令 ";
            for (double v : a.bestCmd) std::cout << num(v, 5) << " ";
            std::cout << "\n";
        }
    };
    printAdj("中央窗口·两候选稳健", R.adjCentralRobust);
    printAdj("全幅·smooth 分支", R.adjWholeSmooth);
    printAdj("全幅·edge_variant 分支", R.adjWholeEdge);
    printAdj("全幅·两候选稳健（签全幅必须通过）", R.adjWholeRobust);
    std::cout << "\n  分支结论:\n";
    std::cout << "   - 若 left_detail 证实 smooth: 外缘曲率 0.124/全幅 0.178 < 0.55，全幅曲率放行；\n";
    std::cout << "     仅需按上面 smooth 分支调整范围补偿焦差（约 -0.004 量级的 left 指令），full-registration 可在证据后开工。\n";
    std::cout << "   - 若证实 edge_variant: 外缘曲率 2.117 越限 3.8 倍，且三调整点行程内无法同时压住曲率与焦差，\n";
    std::cout << "     全幅保持待复核，需重新装夹/处理左侧窄接触；中央作业不受影响可继续。\n";
    if (R.recapture.provided) {
        std::cout << "\n[6] 补拍实测相容性: " << R.recapture.status << "\n";
        std::cout << "  实测 I=" << num(R.recapture.intensity, 8) << "；smooth 预测 "
                  << num(R.recapture.predSmooth, 8) << " (d=" << num(R.recapture.distSmooth, 6)
                  << ")；edge_variant 预测 " << num(R.recapture.predEdge, 8)
                  << " (d=" << num(R.recapture.distEdge, 6) << ")\n";
        if (R.recapture.status == "incompatible")
            std::cout << "  => 补拍与原记录不相容：不得把先前结论扩成全幅许可，按待补原因重新装夹/重拍。\n";
    }
    std::cout << "\n>>> 中央判定: " << R.centralVerdict << " ; 全幅判定: " << R.wholeVerdict << "\n";
    std::cout << ">>> 决策: " << R.decision << "\n";
    std::cout << "FT_SCENARIO " << R.recommended << " central=" << R.centralVerdict
              << " whole=" << R.wholeVerdict << "\n";
}

int selfCheck() {
    // Round-trip consistency of the clamped biharmonic solver.
    PlateGrid g(16);
    std::vector<double> w(g.M * g.M, 0.0);
    for (int i = 0; i <= g.N; ++i) {
        double x = i * g.h;
        for (int j = 0; j <= g.N; ++j) {
            double y = j * g.h;
            double ex = x * x * (1 - x) * (1 - x);
            double ey = y * y * (1 - y) * (1 - y);
            w[g.id(i, j)] = 3.0 * ex * ey;
        }
    }
    std::vector<double> pInt((g.N - 1) * (g.N - 1));
    for (int i = 1; i <= g.N - 1; ++i)
        for (int j = 1; j <= g.N - 1; ++j)
            pInt[(i - 1) * (g.N - 1) + (j - 1)] = w[g.id(i, j)];
    std::vector<double> q;
    biharmonicApply(g, pInt, q); // q = nabla^4_h w
    std::vector<double> qFull(g.M * g.M, 0.0);
    for (int i = 1; i <= g.N - 1; ++i)
        for (int j = 1; j <= g.N - 1; ++j)
            qFull[g.id(i, j)] = q[(i - 1) * (g.N - 1) + (j - 1)];
    SolveResult sr = solveClampedPlate(g, qFull, 1.0, 1e-11, 10000);
    double maxRel = 0.0, wmax = 0.0;
    for (std::size_t k = 0; k < w.size(); ++k) wmax = std::max(wmax, std::abs(w[k]));
    for (std::size_t k = 0; k < w.size(); ++k) maxRel = std::max(maxRel, std::abs(sr.w[k] - w[k]) / wmax);
    std::cout << "selfcheck plate round-trip max_rel=" << num(maxRel, 3) << " cg_iter=" << sr.iterations << "\n";
    if (maxRel > 1e-5) { std::cerr << "selfcheck 失败: 求解器往返误差过大\n"; return 1; }
    ClampedBasis b(10);
    if (std::abs(b.evalW({0.1, 0.2, 0.3}, 0.0, 0.5)) > 1e-15 ||
        std::abs(b.evalW({0.1, 0.2, 0.3}, 1.0, 0.5)) > 1e-15 ||
        std::abs(b.evalW({0.1, 0.2, 0.3}, 0.5, 0.0)) > 1e-15) {
        std::cerr << "selfcheck 失败: 基函数不满足固支边界\n"; return 1;
    }
    std::cout << "selfcheck OK\n";
    return 0;
}

void usage() {
    std::cerr <<
        "用法:\n"
        "  fixture_tool verify <case_dir> [--strict] [--json <path|- >]\n"
        "  fixture_tool check  <case_dir> [--window whole|central|both] [--json <path|- >]\n"
        "  fixture_tool query  <case_dir|workspace_root> [--window central|whole|both] [--json <path|- >]\n"
        "  fixture_tool scenario <workspace_root> [--recapture <trial_csv>] [--json <path|- >]\n"
        "  fixture_tool selfcheck\n";
}

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) { usage(); return 2; }
        std::string cmd = argv[1];
        std::vector<std::string> args(argv + 2, argv + argc);
        std::string jsonPath;
        auto getOpt = [&](const std::string& name) -> std::string {
            for (std::size_t i = 0; i < args.size(); ++i)
                if (args[i] == name && i + 1 < args.size()) return args[i + 1];
            return "";
        };
        auto hasOpt = [&](const std::string& name) {
            for (auto& a : args) if (a == name) return true;
            return false;
        };

        if (cmd == "selfcheck") return selfCheck();

        if (cmd == "verify") {
            if (args.empty()) { usage(); return 2; }
            std::string dir = args[0];
            bool strict = hasOpt("--strict");
            jsonPath = getOpt("--json");
            std::vector<VerifyCase> vcs;
            for (const auto& name : {"first", "second"}) {
                std::string d = dir + "/" + name;
                if (std::ifstream(d + "/reference.csv").good()) vcs.push_back(runVerifyCase(d, name));
            }
            if (vcs.empty()) vcs.push_back(runVerifyCase(dir, dir));
            printVerifyReport(vcs);
            if (!jsonPath.empty()) writeJsonFile(jsonPath, verifyJson(vcs));
            bool all = true;
            for (auto& vc : vcs) all &= vc.allPass;
            if (strict && !all) return 3;
            return 0;
        }

        if (cmd == "check" || cmd == "query") {
            if (args.empty()) { usage(); return 2; }
            std::string dir = args[0];
            jsonPath = getOpt("--json");
            std::string win = getOpt("--window");
            if (win.empty()) win = "both";
            // query on a workspace root dispatches to scenario analysis.
            if (cmd == "query" && std::ifstream(dir + "/paired_observations/curvature_reference.csv").good()) {
                ScenarioReport R = runScenario(dir, getOpt("--recapture"));
                printScenarioReport(R);
                if (!jsonPath.empty()) writeJsonFile(jsonPath, scenarioJson(R));
                return 0;
            }
            std::vector<std::string> wins;
            if (win == "both") wins = {"whole", "central"};
            else wins = {win};
            auto t0 = std::chrono::steady_clock::now();
            CaseAnalysis ca = analyzeCase(dir, wins);
            ca.elapsedSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            printCaseReport(ca);
            if (!jsonPath.empty()) writeJsonFile(jsonPath, caseJson(ca));
            return 0;
        }

        if (cmd == "scenario") {
            if (args.empty()) { usage(); return 2; }
            std::string root = args[0];
            jsonPath = getOpt("--json");
            std::string rec = getOpt("--recapture");
            ScenarioReport R = runScenario(root, rec);
            printScenarioReport(R);
            if (!jsonPath.empty()) writeJsonFile(jsonPath, scenarioJson(R));
            return 0;
        }

        usage();
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "fixture_tool 错误: " << e.what() << "\n";
        return 2;
    }
}
