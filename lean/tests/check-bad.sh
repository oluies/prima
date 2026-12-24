#!/usr/bin/env bash
# Runs fixturecheck on each malformed fixture in tests/bad and requires that it be rejected:
# exit status 1, the reason in <name>.expect printed, and no panic. A fixture the checker
# accepts, or rejects for some other reason, fails this script.
#
# Run from anywhere, after `lake build`: lean/tests/check-bad.sh
set -u
cd "$(dirname "$0")/.."

rejected=0
failures=0
for fixture in tests/bad/*.json; do
  [ -e "$fixture" ] || break
  name=$(basename "$fixture" .json)
  if [ ! -f "tests/bad/$name.expect" ]; then
    echo "FAIL $name: no tests/bad/$name.expect"
    failures=$((failures + 1))
    continue
  fi
  expect=$(cat "tests/bad/$name.expect")
  output=$(lake exe fixturecheck "$fixture" 2>&1)
  status=$?
  if [ "$status" -ne 1 ]; then
    echo "FAIL $name: exit status $status, expected 1"
  elif printf '%s\n' "$output" | grep -qE 'PANIC|index out of bounds|backtrace:'; then
    echo "FAIL $name: the checker panicked"
  elif ! printf '%s\n' "$output" | grep -qF -- "$expect"; then
    echo "FAIL $name: rejected, but not with: $expect"
  else
    echo "ok   $name: $expect"
    rejected=$((rejected + 1))
    continue
  fi
  printf '%s\n' "$output" | sed 's/^/     | /'
  failures=$((failures + 1))
done

echo
if [ "$failures" -ne 0 ] || [ "$rejected" -eq 0 ]; then
  echo "$failures malformed fixtures not rejected as expected ($rejected rejected)"
  exit 1
fi
echo "all $rejected malformed fixtures rejected"
