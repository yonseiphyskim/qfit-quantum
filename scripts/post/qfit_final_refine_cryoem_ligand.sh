#!/bin/bash
set -euo pipefail
# Run in a fresh attempt directory containing the selected ligand/protein PDBs.
if [[ $# -ne 2 ]]; then
  echo 'Usage: qfit_final_refine_cryoem_ligand.sh mapfile.map resolution' >&2
  exit 1
fi
: "${PHENIX:?Source phenix_env.sh before running refinement}"
mapfile=$1
resolution=$2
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
phenix.ready_set hydrogens=false trust_residue_code_is_chemical_components_code=true \
  pdb_file_name="${multiconf}.f_modified.pdb"
cif="${multiconf}.f_modified.ligands.cif"
if [[ ! -s "$cif" ]]; then
  phenix.elbow "$ligand" --output "${multiconf}.f_modified.ligands"
fi
[[ -s "$cif" ]] || { echo 'Ligand restraints were not generated' >&2; exit 1; }
cat > refinement.phil <<EOF
refinement {
  run = *minimization_global rigid_body *local_grid_search morphing simulated_annealing *adp *occupancy *nqh_flips
  macro_cycles = 5
}
EOF
phenix.real_space_refine "${multiconf}.f_modified.pdb" "$mapfile" "$cif" refinement.phil \
  "output.prefix=${prefix}_refined" "resolution=${resolution}"
# Keep Phenix occupancies; do not redistribute them after refinement.
for suffix in pdb log; do
  source="${prefix}_refined_real_space_refined_000.${suffix}"
  [[ -s "$source" ]] || { echo "Missing refined output: $source" >&2; exit 1; }
  cp "$source" "${prefix}_qFit_ligand.${suffix}"
done
