#!/usr/bin/env bash
# Regenerates every Fortran reference file of the repository from the committed inputs (each
# case's DVR.inp, input.json and pes_cuts.json, the CRP data sets and point lists), in dependency order:
#   1. deletes the files the MANIFEST.tsv of each case lists, and the MANIFESTs;
#   2. setup runs (gates 1, 2) and the write2DPES cuts (gate 1c), 3. propagation (gates 3, 4),
#   4. the Fortran restart,
#   5. fine analysis (gate 5, on the fortran_fort21.bin just regenerated),
#   6. the CRP driver on the committed point lists, 7. the SCM driver on the committed point lists
#   and slab files;
# each through its run_*.sh script, which writes the MANIFEST lines. Each step then checks its
# required outputs, and the end runs the ReferenceManifest check. The steps below ARE the list of
# reference cases: a new case adds its step here in the commit that adds the case.
#
# Refuses unless the reference trees are clean (git status: nothing modified or untracked, so the
# result can be compared with git), and checks the install before it deletes anything.
# Scratch directories: one new mktemp -d directory (printed), kept for inspection.
#
# Usage: tools/fortran_reference/regenerate_all.sh   (no arguments)
# Environment: SPODVR_FORTRAN_REF_DIR, SPODVR_FORTRAN_ALLOW_RUNTIME_DRIFT (reference_config.sh);
# TMPDIR (where the scratch directory is made).
# Run time: about 47 min on 4 threads (a sum of the measurements per step: tools/fortran_reference/README.md
# "Regenerating all references").
# Docs: tools/fortran_reference/README.md.
set -euo pipefail
tools_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${tools_dir}/reference_config.sh"

(($# == 0)) || { echo "usage: regenerate_all.sh (no arguments)" >&2; exit 2; }

# Untracked or modified files would be deleted or mixed with the regenerated ones.
dirty="$(git -C "${FORTRAN_REPO_DIR}" status --porcelain -- "${FORTRAN_REFERENCE_TREES[@]}")"
[[ -z "${dirty}" ]] ||
  refuse "the reference trees are not clean (git status: ${dirty//$'\n'/, }); commit, restore or remove those files"
# What the runs and the CRP driver build will check, before anything is deleted.
check_install
check_build_package gfortran-15

# require_outputs DIR FILE...: each FILE (relative to DIR) exists again after its deletion. Only
# this catches a run script that silently stops writing a file the gates read: the script checks
# just its own list, and the gate would skip.
require_outputs() {
  local dir="$1" file
  shift
  for file in "$@"; do
    [[ -f "${dir}/${file}" ]] || refuse "the step wrote no ${dir}/${file}; see its output above"
  done
}

setup() {
  "${tools_dir}/run_setup_reference.sh" "$1"
  require_outputs "${FORTRAN_REPO_DIR}/tests/reference/$1" fortran_setup_stdout.txt debug_asyp.dat pes_reference.txt
}

# pes_cut CASE: the write2DPES cuts of the case's pes_cuts.json, pes_cut_1.dat .. pes_cut_<n>.dat.
pes_cut() {
  local n k outputs=()
  "${tools_dir}/run_pes_cut_reference.sh" "$1"
  n="$(python3 -I -B "${tools_dir}/pes_cuts.py" count "${FORTRAN_REPO_DIR}/tests/reference/$1/pes_cuts.json")"
  for ((k = 1; k <= n; ++k)); do outputs+=("pes_cut_${k}.dat"); done
  require_outputs "${FORTRAN_REPO_DIR}/tests/reference/$1" "${outputs[@]}"
}

propagation() {
  "${tools_dir}/run_propagation_reference.sh" "$1"
  require_outputs "${FORTRAN_REPO_DIR}/tests/reference/$1" \
    fortran_stdout.txt fortran_averages.out fortran_fort21.bin fortran_fort25.txt
}

restart() {
  "${tools_dir}/run_restart_reference.sh"
  require_outputs "${FORTRAN_REPO_DIR}/tests/reference/hardwall_small" fortran_restart_stdout.txt
}

# fine CASE VARIANT...: variant "empty" has no energy in the confidence interval, so no fort.3 and
# no fort.25.
fine() {
  local case_name="$1" variant
  "${tools_dir}/run_fine_analysis_reference.sh" "$@"
  shift
  for variant in "$@"; do
    require_outputs "${FORTRAN_REPO_DIR}/tests/reference/${case_name}/fine_${variant}" DVR.inp stdout.txt fort.10
    [[ "${variant}" == empty ]] ||
      require_outputs "${FORTRAN_REPO_DIR}/tests/reference/${case_name}/fine_${variant}" fort.3 fort.25
  done
}

# driver CASE: one <name>.out per point list <name>.in (kernels: also tables.out).
driver() {
  local dir="${FORTRAN_REPO_DIR}/tests/crplib/reference/$1" input
  "${tools_dir}/run_crp_reference.sh" "$1"
  [[ "$1" != kernels ]] || require_outputs "${dir}" tables.out
  for input in "${dir}"/*.in; do require_outputs "${dir}" "$(basename "${input}" .in).out"; done
}

# scm CASE OUTPUT...: the SCM driver runs of the case; OUTPUT... are their files (<run>.out).
scm() {
  local case_name="$1"
  shift
  "${tools_dir}/run_scm_reference.sh" "${case_name}"
  require_outputs "${FORTRAN_REPO_DIR}/tests/scm/reference/${case_name}" "$@"
}

export TMPDIR
TMPDIR="$(mktemp -d)"
echo "* Scratch directories in ${TMPDIR}"
start=$(date +%s)

# 1. The generated files of the previous generation, as their MANIFESTs list them.
manifests=()
shopt -s nullglob
for tree in "${FORTRAN_REFERENCE_TREES[@]}"; do manifests+=("${FORTRAN_REPO_DIR}/${tree}"/*/MANIFEST.tsv); done
shopt -u nullglob
((${#manifests[@]} > 0)) || refuse "no MANIFEST.tsv in ${FORTRAN_REFERENCE_TREES[*]}; restore them from git"
python3 -I -B "${tools_dir}/refdata.py" manifest delete "${manifests[@]%/MANIFEST.tsv}"

# 2. Setup (potential-only) runs.
setup hardwall_small
setup cu111_dailight_short_sym
setup cu111_dailight_small
setup cu111_dailight_oblique
setup cu111_dailight_morph_small
setup cu111_dailight_morph_oblique
setup cu111_dailight_morph_hetero
setup cu111_persson_small
setup crp_c3v_synthetic_small
setup crp_c4v_synthetic_small
setup crp_c6v_synthetic_small
setup crp_cu111_srp48_small
setup scm_cu111_srp48_small
setup scm_cu111_srp48_small_rescaling_off

# 2b. write2DPES cuts (gate 1c).
pes_cut hardwall_small
pes_cut cu111_dailight_small
pes_cut cu111_persson_small
pes_cut crp_cu111_srp48_small
pes_cut scm_cu111_srp48_small

# 3. Propagation runs.
propagation hardwall_short
propagation hardwall_small
propagation cu111_dailight_short
propagation cu111_dailight_short_sym
propagation cu111_dailight_short_lowz
propagation cu111_dailight_small
propagation cu111_dailight_oblique
propagation cu111_dailight_morph_short
propagation scm_cu111_srp48_small

# 4. The Fortran restart (hardwall_small in two parts).
restart

# 5. Fine analysis of the regenerated BK coefficients.
fine hardwall_small full truncated small empty
fine cu111_dailight_small full
fine cu111_dailight_oblique full

# 6. The CRP library driver on the committed point lists and data sets.
driver kernels
driver c3v_impulse_15
driver c3v_impulse_2
driver c3v_impulse_21
driver c3v_impulse_27
driver c3v_impulse_6
driver c3v_impulse_9
driver c3v_missing_extra_cut
driver c3v_pairwise
driver c4v_impulse_13
driver c4v_impulse_2
driver c4v_impulse_6
driver c4v_impulse_9
driver c4v_negative_spacing
driver c4v_pairwise
driver c6v_impulse_1
driver c6v_impulse_10
driver c6v_impulse_15
driver c6v_impulse_5
driver c6v_pairwise
driver c6v_pairwise_angstrom
driver cu111_srp48

# 7. The SCM driver (the correction alone, the CRP and their sum) on the committed inputs.
scm example rescaling_on.out rescaling_off.out
scm synthetic v3_slab3_rescaling_on.out v2_slab2_rescaling_off.out

# Every MANIFEST line names an existing file with the recorded sha256 (ctest ReferenceManifest.FilesMatch).
cmake -DROOT="${FORTRAN_REPO_DIR}" -P "${tools_dir}/ReferenceManifest.cmake"
echo "* All references regenerated in $(($(date +%s) - start)) s; compare them with git (git status, git diff)"
