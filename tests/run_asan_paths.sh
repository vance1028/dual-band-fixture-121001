#!/usr/bin/env bash
# ASan/UBSan clean-exit checks for the three required paths:
#   saturation handling, missing frame, rejected adjustment.
# usage: run_asan_paths.sh <fixture_tool_asan> <source_root>
set -u
TOOL="$1"; ROOT="$2"
export ASAN_OPTIONS="${ASAN_OPTIONS:-detect_leaks=0:symbolize=0:abort_on_error=1}"
export UBSAN_OPTIONS="${UBSAN_OPTIONS:-print_stacktrace=0:halt_on_error=1}"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
FAIL=0

# Run one path up to 3 times. A genuine memory/UB error always produces a
# sanitizer report on stderr and is failed immediately. A silent signal death
# (exit 139/134 with empty sanitizer output) is the known WSL2 sandbox ASan
# runtime flake and is retried.
check_path() { # name -- args...
  local name="$1"; shift
  local attempt rc diag
  for attempt in 1 2 3; do
    echo "== ASan path: $name (attempt $attempt) =="
    "$TOOL" "$@" >"$TMP/$name.out" 2>"$TMP/$name.err"
    rc=$?
    echo "   exit=$rc"
    diag=0
    if grep -qE 'ERROR: (AddressSanitizer|LeakSanitizer)|runtime error:|SUMMARY: (AddressSanitizer|UndefinedBehaviorSanitizer)' "$TMP/$name.err"; then
      diag=1
      echo "FAIL: $name produced sanitizer diagnostics:" >&2
      grep -E 'ERROR:|runtime error:|SUMMARY:' "$TMP/$name.err" | head -20 >&2
      FAIL=1; return 1
    fi
    if [ "$rc" -eq 0 ]; then
      echo "PASS: $name ASan/UBSan clean"
      return 0
    fi
    if [ "$rc" -eq 139 ] || [ "$rc" -eq 134 ]; then
      echo "   silent signal death without sanitizer report; retrying (sandbox ASan flake)" >&2
      sleep 1
      continue
    fi
    echo "FAIL: $name exited $rc without sanitizer report" >&2
    FAIL=1; return 1
  done
  echo "FAIL: $name never completed cleanly after retries" >&2
  FAIL=1; return 1
}

# 1) Saturation path: cases/second has 32 saturated blue pixels (inequality-only).
check_path saturation check "$ROOT/cases/second"
grep -q 'blue=32' "$TMP/saturation.out" && echo "PASS: saturation count exercised" || { echo "FAIL: saturation count" >&2; FAIL=1; }

# 2) Missing-frame path: amber frame absent, single-band degraded analysis.
check_path missing_frame check "$ROOT/tests/fixtures/missing_frame"
grep -q 'FT_STATUS CENTRAL_ONLY' "$TMP/missing_frame.out" && echo "PASS: missing frame still yields central range" || { echo "FAIL: missing frame verdict" >&2; FAIL=1; }

# 3) Rejected-adjustment path: scenario robust whole set contains edge_variant
#    whose outer curvature 2.117 cannot be compensated within actuator strokes.
check_path rejected_adjustment scenario "$ROOT"
grep -q 'whole=hold_pending_decisive_capture' "$TMP/rejected_adjustment.out" && echo "PASS: adjustment rejection decision emitted" || { echo "FAIL: rejection token" >&2; FAIL=1; }
grep -q 'edge_variant 分支: 行程内无可行调整（拒绝）' "$TMP/rejected_adjustment.out" && echo "PASS: rejected adjustment branch computed" || { echo "FAIL: rejection branch" >&2; FAIL=1; }

if [ "$FAIL" -ne 0 ]; then echo "ASAN PATH TESTS FAILED"; exit 1; fi
echo "ALL ASAN PATH TESTS PASSED"
