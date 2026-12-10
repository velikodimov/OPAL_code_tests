#!/usr/bin/env bash
# GAUSSMATCHED at every charge per bunch from Q_MIN to Q_MAX pC (step 1 pC), with both OPAL
# builds: unpatched/Q_<pC>pC/ with OPAL_UNPATCHED, patched/Q_<pC>pC/ with OPAL_PATCHED
# (OPAL 2024.1.0 with ../sc_swap.patch). N_JOBS serial runs at a time. OPAL's per-iteration
# files in data/maps/ are deleted after each run. Run from this folder:
#   OPAL_UNPATCHED=/path/to/opal OPAL_PATCHED=/path/to/opal-patched ./run.sh
# with OPAL's environment loaded (e.g. source <opal>/etc/profile.d/opal.sh).
Q_MIN=20     # pC
Q_MAX=120    # pC, well above both limits
N_JOBS=8     # parallel runs
for build in unpatched patched; do
  for q in $(seq $Q_MIN $Q_MAX); do
    d=$build/Q_${q}pC
    mkdir -p $d
    cp gaussmatched.in $d/
    echo "REAL Q_BUNCH = $q;   // pC, charge per bunch of this run (run.sh)" > $d/charge.dat
    echo $d
  done
done | xargs -P "$N_JOBS" -I{} bash -c '
  cd "{}" || exit
  bin=$OPAL_UNPATCHED; [[ "{}" == patched/* ]] && bin=$OPAL_PATCHED
  "$bin" gaussmatched.in > log 2>&1
  rm -rf data/maps
  echo "done {}"
'
