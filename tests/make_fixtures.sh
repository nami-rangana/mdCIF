#!/bin/bash
# Build the replica-exchange test fixtures in tests/data/ from two real runs (read-only).
#
#   tests/make_fixtures.sh [meld|trem|trem_ext|all]      (default: all)
#
# Each set is a small copy of a real run directory: strided coordinates written by cpptraj
# (NetCDF = reference format, plus DCD, Amber ASCII crd and multi-model PDB), the run's own
# energy output (rem.log) trimmed to the same frames, and the inputs a reader needs. The XTC copy
# is converted from the NetCDF with MDAnalysis at precision 4 (cpptraj's XTC writer has no
# precision option; XTC's default 0.001 nm = 0.01 A rounding fails the 1e-3 A loader test).
# tests/data/README.md documents every file; fixture.json in each set records the frame numbers.
#
# Sources (HiPerGator):
#   meld: pmemd-MELD (-rem 6) run with ADAPT, 30 rungs x 10000 frames, 1101 atoms, 50 ps/frame
#         /orange/alberto.perezant/t.desilva/amber_systems/2N2U/run1_500
#         rungs 27-30 (alpha 0.66-1.0 at 550 K, where the restraint scalers differ),
#         frames 384..414 step 2: 8 frames before and 8 after the adaptation at step 400
#   trem: Amber T-REMD (-rem 1) of 2F4K in GB, no restraints, 6 replicas, 582 atoms, 0.5 ps/frame,
#         made for this purpose (scratch/fixture_src/trem_2f4k/run.sh, sander.MPI); the job hit
#         its 6 h limit after 584 frames, and rem.log was flushed through exchange 289
#         frames 40..560 step 40 of every replica (all block ends, each with its exchange logged).
#         cpptraj carries sander's remd_* variables through (remd_values as (frame,
#         remd_dimension), sander writes (frame,)) and adds no temp0.
#   trem_ext: the same run continued in segments: the original (frames 8..584 step 48, rem.log
#         from exchange 4) + two 20-ps pmemd.cuda.MPI segments copied whole, ext01 and ext02
#         (scratch/villin_ext/b_chain: frames every 10 ps, 20 exchanges each; ext01's replicas
#         4 and 5 start from their 291.5-ps frames with t=292.0), with the restarts their
#         irest=1 replicas start from (start.rst.00R, ext01.rst.00R).
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
OUT=$HERE/data
CPPTRAJ=${CPPTRAJ:-/blue/alberto.perezant/t.desilva/amber_L4/bin/cpptraj}
PY=${PY:-/blue/alberto.perezant/t.desilva/conda/envs/mdcif/bin/python}
MELD_SRC=${MELD_SRC:-/orange/alberto.perezant/t.desilva/amber_systems/2N2U/run1_500}
TREM_SRC=${TREM_SRC:-$HERE/../scratch/fixture_src/trem_2f4k}
EXT_SRC=${EXT_SRC:-$HERE/../scratch/villin_ext/b_chain}
export PYTHONPATH=   # the user's shell points PYTHONPATH at AmberTools' site-packages

# cpptraj: one strided copy of one trajectory, in every format (trajin: start stop offset,
# 1-based and inclusive; trajout keywords checked with `help Formats trajout`, cpptraj V7.10.0)
strided_copies () {  # prmtop source dest_nc formats_prefix start stop stride
    local prmtop=$1 src=$2 nc=$3 prefix=$4 start=$5 stop=$6 stride=$7
    "$CPPTRAJ" -p "$prmtop" > "$prefix.cpptraj.log" <<EOF
trajin $src $start $stop $stride
trajout $nc netcdf remdtraj
trajout $prefix.dcd dcd
trajout $prefix.mdcrd crd
trajout $prefix.pdb pdb model
run
EOF
    grep -q "frames" "$prefix.cpptraj.log" || { echo "cpptraj failed: $prefix.cpptraj.log"; exit 1; }
}

build_meld () {
    local set=$OUT/remd_meld_2n2u start=384 stop=414 stride=2
    rm -rf "$set"; mkdir -p "$set/formats"
    for r in 027 028 029 030; do
        strided_copies "$MELD_SRC/2N2U_HMR.prmtop" "$MELD_SRC/meld.nc.$r" "$set/meld.nc.$r" \
            "$set/formats/test_small.r$r" $start $stop $stride
    done
    "$PY" "$HERE/fixture_tools.py" meld "$MELD_SRC" "$set" --rungs 27 28 29 30 \
        --start $start --stop $stop --stride $stride --cpptraj "$CPPTRAJ"
    rm -f "$set"/formats/*.cpptraj.log
}

build_trem () {
    local set=$OUT/remd_trem_2f4k start=40 stop=560 stride=40
    [ -s "$TREM_SRC/rem.log" ] || { echo "no T-REMD source run in $TREM_SRC (run its run.sh)"; exit 1; }
    rm -rf "$set"; mkdir -p "$set/formats"
    for r in 001 002 003 004 005 006; do
        strided_copies "$TREM_SRC/2f4k.prmtop" "$TREM_SRC/remd.nc.$r" "$set/remd.nc.$r" \
            "$set/formats/test_small.r$r" $start $stop $stride
    done
    "$PY" "$HERE/fixture_tools.py" trem "$TREM_SRC" "$set" --rungs 1 2 3 4 5 6 \
        --start $start --stop $stop --stride $stride --cpptraj "$CPPTRAJ"
    rm -f "$set"/formats/*.cpptraj.log
}

build_trem_ext () {
    local set=$OUT/remd_trem_2f4k_ext start=8 stride=48
    [ -s "$TREM_SRC/rem.log" ] || { echo "no T-REMD source run in $TREM_SRC (run its run.sh)"; exit 1; }
    [ -s "$EXT_SRC/ext02.rem.log" ] || { echo "no continuation segments ext01, ext02 in $EXT_SRC"; exit 1; }
    rm -rf "$set"; mkdir -p "$set"
    for r in 001 002 003 004 005 006; do
        "$CPPTRAJ" -p "$TREM_SRC/2f4k.prmtop" > "$set/cpptraj.$r.log" <<EOF
trajin $TREM_SRC/remd.nc.$r $start last $stride
trajout $set/remd.nc.$r netcdf remdtraj
run
EOF
        grep -q "frames" "$set/cpptraj.$r.log" || { echo "cpptraj failed: $set/cpptraj.$r.log"; exit 1; }
    done
    "$PY" "$HERE/fixture_tools.py" ext "$TREM_SRC" "$set" --ext-src "$EXT_SRC" \
        --segments ext01 ext02 --start $start --stride $stride --cpptraj "$CPPTRAJ"
    rm -f "$set"/cpptraj.*.log
}

case "${1:-all}" in
    meld) build_meld ;;
    trem) build_trem ;;
    trem_ext) build_trem_ext ;;
    all) build_meld; build_trem; build_trem_ext ;;
    *) echo "usage: $0 [meld|trem|trem_ext|all]"; exit 2 ;;
esac
du -ch --apparent-size "$OUT"/remd_* | tail -1
