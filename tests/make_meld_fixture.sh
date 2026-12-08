#!/bin/bash
# OpenMM-MELD fixture: a tiny MELD run made for the tests, then trimmed into
# tests/data/remd_openmm_meld (not a copy of anyone's production data).
#   srun --account=alberto.perezant --qos=alberto.perezant --cpus-per-task=4 --mem=8gb \
#        --time=02:00:00 tests/make_meld_fixture.sh
# The run (setup_meld.py, ~15 min on CPU, Reference platform) lives in the git-ignored
# scratch/remd_src/meld/; setup_meld.py is copied into the fixture.
set -e
ROOT=$(cd "$(dirname "$0")/.." && pwd)
SRC=$ROOT/scratch/remd_src/meld
MELD=/blue/alberto.perezant/t.desilva/conda/envs/meld/bin
MDCIF=/blue/alberto.perezant/t.desilva/conda/envs/mdcif/bin
export PYTHONPATH= OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
if [ ! -d "$SRC/Data/Blocks" ]; then
    cd "$SRC"
    PATH=$MELD:$PATH $MELD/python setup_meld.py > setup.log 2>&1
    PATH=$MELD:$PATH $MELD/launch_remd_multiplex --platform Reference > run.log 2>&1
fi
$MDCIF/python "$ROOT/tests/make_meld_fixture.py" "$SRC" "$ROOT/tests/data/remd_openmm_meld"
