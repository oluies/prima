#!/usr/bin/env bash
# Prove the contracts in KernelLoops.scala with Stainless.
#
#   stainless/verify.sh [path to the stainless launcher]
#
# The launcher defaults to `stainless` on the PATH. The contracts are the lines
# of KernelLoops.scala that begin `//@`; this removes that prefix, so that
# Stainless reads the file Prima compiles with its contracts switched on, and
# gives it to Stainless together with KernelSpecs.scala.
set -euo pipefail

here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/.." && pwd)"
launcher="${1:-stainless}"
source="$root/modules/prima-core/src/main/scala/io/github/oluies/prima/kernels/KernelLoops.scala"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

# `    //@ code` becomes `    code`: the indentation is kept, which Scala 3 reads.
sed -E 's|^([[:space:]]*)//@ |\1|' "$source" > "$work/KernelLoops.scala"

# Nothing may be left that only looks like a contract, and the result must differ from the
# source: a run that switched no contract on would prove a file with nothing to prove.
if grep -nE '^[[:space:]]*//@' "$work/KernelLoops.scala"; then
  echo "a //@ line was not switched on (it needs one space after //@)" >&2
  exit 1
fi
# Nor may a contract follow code on its line, where the sed above does not reach it. A `//@` in
# the prose of a comment is followed by a backquote.
if grep -nE '//@([^`]|$)' "$work/KernelLoops.scala"; then
  echo "a //@ after code on the same line is not switched on: give it a line of its own" >&2
  exit 1
fi
if cmp -s "$source" "$work/KernelLoops.scala"; then
  echo "KernelLoops.scala has no contracts" >&2
  exit 1
fi

# cvc5, because the default solver answers "unknown" to floating point and Z3 times out on
# some of it. Not strict arithmetic, which forbids every comparison that might involve a NaN:
# the primal step compares a step that may be NaN on purpose, and the contracts say what
# then holds. The cache is off so that every condition is proved by this run.
"$launcher" "$work/KernelLoops.scala" "$here/KernelSpecs.scala" \
  --solvers=smt-cvc5 --strict-arithmetic=false --timeout=120 \
  --vc-cache=false --no-colors
