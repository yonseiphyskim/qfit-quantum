#!/bin/bash
set -euo pipefail
# Run in a fresh attempt directory containing the selected ligand/protein PDBs.
if [[ $# -lt 2 ]]; then
  echo 'Usage: qfit_final_refine_cryoem_ligand.sh mapfile.map resolution [verified-restraints.cif ...]' >&2
  exit 1
fi
: "${PHENIX:?Source phenix_env.sh before running refinement}"
mapfile=$1
resolution=$2
shift 2
script_dir="$(cd "$(dirname "$0")" && pwd)"
multiconf=multiconformer_ligand_bound_with_protein.pdb
ligand=multiconformer_ligand_only.pdb
for file in "$mapfile" "$multiconf" "$ligand"; do
  [[ -s "$file" ]] || { echo "Missing input: $file" >&2; exit 1; }
done
command -v remove_duplicates >/dev/null
prefix="$(basename "${mapfile%.*}")"
for suffix in pdb log; do
  [[ ! -e "${prefix}_qFit_ligand.${suffix}" ]] || { echo 'Use a new attempt directory' >&2; exit 1; }
done
remove_duplicates "$multiconf"
phenix.pdbtools remove='element H' "${multiconf}.fixed"
if [[ $# -gt 0 ]]; then
  cifs=("$@")
else
  phenix.ready_set hydrogens=false trust_residue_code_is_chemical_components_code=true \
    pdb_file_name="${multiconf}.f_modified.pdb"
  cif="${multiconf}.f_modified.ligands.cif"
  if [[ ! -s "$cif" ]]; then
    phenix.elbow "$ligand" --output "${multiconf}.f_modified.ligands"
  fi
  cifs=("$cif")
fi
for cif in "${cifs[@]}"; do
  [[ -s "$cif" ]] || { echo "Missing ligand restraints: $cif" >&2; exit 1; }
done
cat > refinement.phil <<EOF
refinement {
  run = *minimization_global rigid_body *local_grid_search morphing simulated_annealing *adp *occupancy *nqh_flips
  macro_cycles = 5
}
EOF
phenix.python "$script_dir/real_space_refine_auto.py" "${multiconf}.f_modified.pdb" "$mapfile" "${cifs[@]}" refinement.phil \
  "output.prefix=${prefix}_refined" "resolution=${resolution}" scattering_table=electron
refined="${prefix}_refined_real_space_refined_000"
for suffix in pdb log; do
  [[ -s "${refined}.${suffix}" ]] || { echo "Missing refined output: ${refined}.${suffix}" >&2; exit 1; }
done
# qFit Python supplies Structure; Phenix Python is used only for refinement.
python "$script_dir/postprocess_cryoem_ligand.py" "${refined}.pdb" "${prefix}_qFit_ligand.pdb" --cutoff 0.09 --ligand "$ligand"
cp "${refined}.log" "${prefix}_qFit_ligand.log"
