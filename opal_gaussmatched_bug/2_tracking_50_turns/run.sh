#!/usr/bin/env bash
# 50 turns of each build's own GAUSSMATCHED beam at that build's bunch-charge limit
# (../1_bunch_charge_scan/sc_limits.csv): unpatched/ with OPAL_UNPATCHED at 41 pC,
# patched/ with OPAL_PATCHED (OPAL 2024.1.0 with ../sc_swap.patch) at 70 pC, one after the
# other, each with NP MPI processes. GAUSSMATCHED's per-iteration files in data/maps/
# (about 280 MB a run) are deleted after the run. Run from this folder:
#   OPAL_UNPATCHED=/path/to/opal OPAL_PATCHED=/path/to/opal-patched ./run.sh
# with OPAL's environment loaded (e.g. source <opal>/etc/profile.d/opal.sh).
NP=16
Q_UNPATCHED=41   # pC, unpatched limit (../1_bunch_charge_scan/sc_limits.csv)
Q_PATCHED=70     # pC, patched limit (same)
for build in unpatched patched; do
  if [[ $build == patched ]]; then bin=$OPAL_PATCHED; q=$Q_PATCHED; else bin=$OPAL_UNPATCHED; q=$Q_UNPATCHED; fi
  mkdir -p $build
  cp track_gaussmatched.in $build/
  echo "REAL Q_BUNCH = $q;   // pC, charge per bunch: this build's limit (run.sh)" > $build/charge.dat
  ( cd $build && mpirun -np $NP "$bin" track_gaussmatched.in > log 2>&1; rm -rf data/maps )
  echo "done $build"
done
