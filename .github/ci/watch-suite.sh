#!/usr/bin/env bash
# Runs the test suite with its output on the screen and in LOG, and watches it. When LOG has not grown for
# STALL_SECONDS (default 300), it says HUNG in LOG, takes three thread dumps of the suite's JVM ten seconds apart into
# DUMPS and ends the JVM. A passing suite is never silent for long (26 s at most on GitHub's Linux and Windows runners,
# 2026-12-02), so a hang costs five minutes instead of the job's hour, and the dumps say where it hung (one did, once,
# on bare Xvfb, in the first test that opens a window).
#
# usage: watch-suite.sh LOG DUMPS MAIN_CLASS command [args...]
#   MAIN_CLASS is how `jps -l` names the suite's JVM (org.forester.test.Test).
# The last line of LOG is always "suite exit status: N"; the job decides pass/fail from the suite's own tally.
set +e
LOG=$1
DUMPS=$2
MAIN=$3
shift 3
STALL=${STALL_SECONDS:-300}
: > "$LOG"
( "$@" 2>&1 | tee -a "$LOG"; echo "suite exit status: ${PIPESTATUS[0]}" | tee -a "$LOG" ) &
RUNNER=$!
size=-1
silent=0
while kill -0 "$RUNNER" 2>/dev/null; do
  sleep 1
  now=$(wc -c < "$LOG")
  if [ "$now" = "$size" ]; then silent=$((silent + 1)); else silent=0; size=$now; fi
  if [ "$silent" -ge "$STALL" ]; then
    pid=$(jps -l | awk -v m="$MAIN" '$2 == m { print $1 }')
    echo "HUNG: no output for ${STALL} s; three thread dumps of JVM ${pid:-(not found)} in ${DUMPS}" | tee -a "$LOG"
    for k in 1 2 3; do
      echo "=== thread dump ${k} of 3, $(date -u +%H:%M:%S) UTC" >> "$DUMPS"
      jstack -l "$pid" >> "$DUMPS" 2>&1
      sleep 10
    done
    case "$(uname -s)" in
      MINGW* | MSYS* | CYGWIN*) taskkill //F //PID "$pid" ;;
      *) kill -9 "$pid" ;;
    esac
    sleep 5
    # the JVM not found, or not gone: end the runner itself so the step does not wait out its timeout
    kill -9 "$RUNNER" 2>/dev/null
    break
  fi
done
wait "$RUNNER"
exit 0
