#!/bin/bash -l

# Print which step failed and end the install. Each step below calls it on failure. `set -e` is not used:
# the shell files of conda and micromamba that this script sources are not written for it.
fail() {
    echo "Error: the install of T3 stopped, this step failed: $1" >&2
    exit 1
}

# Check if Micromamba is installed
if [ -x "$(command -v micromamba)" ]; then
    echo "Micromamba is installed."
    COMMAND_PKG=micromamba
# Check if Mamba is installed
elif [ -x "$(command -v mamba)" ]; then
    echo "Mamba is installed."
    COMMAND_PKG=mamba
# Check if Conda is installed
elif [ -x "$(command -v conda)" ]; then
    echo "Conda is installed."
    COMMAND_PKG=conda
else
    echo "Micromamba, Mamba, and Conda are not installed. Please download and install one of them - we strongly recommend Micromamba or Mamba."
    exit 1
fi

# Set up Conda/Micromamba environment
if [ "$COMMAND_PKG" == "micromamba" ]; then
    eval "$(micromamba shell hook --shell=bash)"
    micromamba activate base
    BASE=$MAMBA_ROOT_PREFIX
    # shellcheck source=/dev/null
    source "$BASE/etc/profile.d/micromamba.sh"
else
    BASE=$(conda info --base)
    # shellcheck source=/dev/null
    source "$BASE/etc/profile.d/conda.sh"
fi

# Create or update rmg_env from T3's own spec (package mode: rmgpy, arkane and the RMG database all
# come from the pinned conda packages, so no RMG-Py or RMG-database clone is needed or compiled).
# devtools/check_rmg_env.py, run at the end, asserts the result matches the spec.
if { $COMMAND_PKG env list | grep 'rmg_env'; } >/dev/null 2>&1; then
    $COMMAND_PKG env update -n rmg_env -f devtools/rmg_env.yml
else
    $COMMAND_PKG env create -f devtools/rmg_env.yml
fi || fail "create or update rmg_env from devtools/rmg_env.yml"

# Temporarily change directory to parent to install sibling repos
pushd .

# Create or update t3_env
cd ..
cd T3 || { echo "Cannot find T3 directory"; exit 1; }
if { $COMMAND_PKG env list | grep 't3_env'; } >/dev/null 2>&1; then
    $COMMAND_PKG env update -n t3_env -f environment.yml
else
    $COMMAND_PKG env create -f environment.yml
fi || fail "create or update t3_env from T3's environment.yml"

# Switch to t3_env and clone/install ARC
if [ "$COMMAND_PKG" == "micromamba" ]; then
    micromamba activate t3_env
else
    conda activate t3_env
fi || fail "activate t3_env, to install ARC"

cd ..
if [ -d "./ARC" ]; then
    cd ARC || fail "enter the ARC folder next to T3"
    git pull https://github.com/ReactionMechanismGenerator/ARC \
        || fail "git pull in the ARC folder next to T3; git's own message is above. If this folder has commits or changes of its own, either bring it up to date by hand and run 'make install' again, or keep it as it is and follow 'Option 2: Manual installation' in docs/installation.md"
else
    git clone https://github.com/ReactionMechanismGenerator/ARC \
        || fail "clone ARC next to T3"
    cd ARC || fail "enter the ARC folder next to T3"
fi

PYTHONPATH=$PYTHONPATH:$(pwd)
export PYTHONPATH
echo "export PYTHONPATH=$PYTHONPATH:$(pwd)" >> ~/.bashrc
if { $COMMAND_PKG env list | grep 'arc_env'; } >/dev/null 2>&1; then
    $COMMAND_PKG env update -n arc_env -f environment.yml
else
    $COMMAND_PKG env create -f environment.yml
fi || fail "create or update arc_env from ARC's environment.yml"

if [ "$COMMAND_PKG" == "micromamba" ]; then
    micromamba activate arc_env
else
    conda activate arc_env
fi || fail "activate arc_env"

make install-all || fail "'make install-all' in the ARC folder; ARC's own message above names the tool"

conda deactivate

# Restore original directory
popd || exit

# Assert that rmg_env is the pinned environment, reached the way T3 reaches it (package mode).
if [ "$COMMAND_PKG" == "micromamba" ]; then
    micromamba activate t3_env
else
    conda activate t3_env
fi || fail "activate t3_env, to check rmg_env"
python devtools/check_rmg_env.py || fail "check rmg_env with devtools/check_rmg_env.py"
