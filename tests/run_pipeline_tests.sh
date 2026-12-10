#!/usr/bin/env bash
# End-to-end pipeline checks for fixture_tool (normal build).
# usage: run_pipeline_tests.sh <fixture_tool> <source_root>
set -u
TOOL="$1"; ROOT="$2"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
FAIL=0

ok()   { echo "PASS: $1"; }
bad()  { echo "FAIL: $1" >&2; FAIL=1; }

run() { # name -- command...
  local name="$1"; shift
  "$@" >"$TMP/$name.out" 2>"$TMP/$name.err"
  local rc=$?
  echo "$rc" >"$TMP/$name.rc"
  return 0
}
assert_grep() { # name pattern
  if grep -qE "$2" "$TMP/$1.out"; then ok "$1: $2"; else bad "$1: missing pattern '$2'"; fi
}
assert_rc() { # name expected_rc
  local rc; rc="$(cat "$TMP/$1.rc")"
  if [ "$rc" = "$2" ]; then ok "$1 exit=$rc"; else bad "$1 expected exit $2 got $rc"; fi
}
assert_json() { # name jsonfile
  if python3 -m json.tool "$2" >/dev/null 2>&1; then ok "$1 JSON valid"; else bad "$1 JSON invalid: $2"; fi
}

# 1) Numerical acceptance on both supplied synthetic states.
run verify_first "$TOOL" verify "$ROOT/cases/first" --strict --json "$TMP/vf.json"
assert_rc verify_first 0
assert_grep verify_first 'FT_VERIFY PASS'
assert_json verify_first "$TMP/vf.json"
grep -q '"convergence_order_fit": 1\.[89]' "$TMP/vf.json" && ok "first convergence order >=1.8" || bad "first convergence order"

run verify_second "$TOOL" verify "$ROOT/cases/second" --strict --json "$TMP/vs.json"
assert_rc verify_second 0
assert_grep verify_second 'FT_VERIFY PASS'
assert_json verify_second "$TMP/vs.json"
grep -q '"convergence_order_fit": 1\.[89]' "$TMP/vs.json" && ok "second convergence order >=1.8" || bad "second convergence order"
grep -q '"all_pass": true' "$TMP/vs.json" && ok "second all_pass" || bad "second all_pass"

# 2) Operational check on the two cases (saturation paths included).
run check_first "$TOOL" check "$ROOT/cases/first" --json "$TMP/cf.json"
assert_rc check_first 0
assert_grep check_first 'FT_STATUS WHOLE_AVAILABLE'
assert_grep check_first '饱和像素'
assert_json check_first "$TMP/cf.json"
grep -q '"within_instrument_interval": true' "$TMP/cf.json" && ok "first pixel predictions within instrument" || bad "first pixel interval"

run check_second "$TOOL" check "$ROOT/cases/second" --json "$TMP/cs.json"
assert_rc check_second 0
assert_grep check_second 'blue=32'
assert_json check_second "$TMP/cs.json"

# 3) Scenario decision: indistinguishability, timing, recommended capture, hold.
run scenario "$TOOL" scenario "$ROOT" --json "$TMP/sc.json"
assert_rc scenario 0
assert_grep scenario 'FT_SCENARIO left_detail'
assert_grep scenario 'central=go_proven_bounds'
assert_grep scenario 'whole=hold_pending_decisive_capture'
assert_grep scenario '推荐占用补拍: left_detail'
assert_grep scenario '帧可读 t=11s'
assert_grep scenario 't=14s'
assert_grep scenario 'edge_variant 分支: 行程内无可行调整（拒绝）'
assert_json scenario "$TMP/sc.json"
grep -q '"recommended_capture": "left_detail"' "$TMP/sc.json" && ok "recommended left_detail" || bad "recommended capture"
grep -q '"whole_verdict": "hold_pending_decisive_capture"' "$TMP/sc.json" && ok "whole hold token" || bad "whole hold token"

# 4) Missing frame -> degraded but still gives central range; never whole grant.
run missing_frame "$TOOL" check "$ROOT/tests/fixtures/missing_frame" --json "$TMP/mf.json"
assert_rc missing_frame 0
assert_grep missing_frame 'FT_STATUS CENTRAL_ONLY'
assert_grep missing_frame 'insufficient_data'
assert_grep missing_frame '可采用调整范围'
assert_json missing_frame "$TMP/mf.json"
grep -q '"status": "insufficient_data"' "$TMP/mf.json" && ok "missing frame whole insufficient" || bad "missing frame status"

# 5) Incompatible re-capture -> flagged, no extension of prior conclusions.
run incompatible "$TOOL" scenario "$ROOT" --recapture "$ROOT/tests/fixtures/incompatible_recapture.csv" --json "$TMP/ic.json"
assert_rc incompatible 0
assert_grep incompatible '相容性: incompatible'
assert_json incompatible "$TMP/ic.json"
grep -q '"status": "incompatible"' "$TMP/ic.json" && ok "incompatible recapture token" || bad "incompatible token"

# 6) Self-check of the plate solver round trip and clamped basis.
run selfcheck "$TOOL" selfcheck
assert_rc selfcheck 0
assert_grep selfcheck 'selfcheck OK'

echo
if [ "$FAIL" -ne 0 ]; then echo "PIPELINE TESTS FAILED"; exit 1; fi
echo "ALL PIPELINE TESTS PASSED"
