#!/bin/bash
set -euo pipefail
# The archived benchmark used Phenix 2.1-6048; reflection PHIL syntax is detected below.

qfit_usage() {
  echo >&2 "Usage:";
  echo >&2 "  $0 mapfile.mtz [multiconformer_ligand_bound_with_protein.pdb] [multiconformer_ligand_only.pdb] [--BDC BDC_value]";
  echo >&2 "";
  echo >&2 "mapfile.mtz, multiconformer_ligand_bound_with_protein.pdb, and multiconformer_ligand_only.pdb MUST exist in this directory.";
  echo >&2 "Outputs will be written to mapfile_qFit_ligand.{pdb|mtz|log}.";
  exit 1;
}

#___________________________SOURCE__________________________________
# Check that Phenix is loaded
if [ -z "${PHENIX:-}" ]; then
  echo >&2 "I require PHENIX but it's not loaded.";
  echo >&2 "Please \`source phenix_env.sh\` from where it is installed.";
  exit 1;
else
  export PHENIX_OVERWRITE_ALL=true;
fi

# Check that qFit is loaded.
command -v remove_duplicates >/dev/null 2>&1 || {
  echo >&2 "I require qFit (remove_duplicates) but it's not loaded.";
  echo >&2 "Please activate the environment where qFit is installed.";
  echo >&2 "   e.g. conda activate qfit"
  exit 1;
}

# Initialize variables
BDC_value=""
mapfile=""
multiconf=""
multiconf_lig=""

# Parse the positional arguments and optional --BDC flag
while [[ $# -gt 0 ]]; do
  case $1 in
    --BDC)
      [[ $# -ge 2 ]] || qfit_usage
      BDC_value=$2
      shift 2
      ;;
    *.mtz)
      mapfile=$1
      shift
      ;;
    *.pdb)
      if [[ -z "$multiconf" ]]; then
        multiconf=$1
      elif [[ -z "$multiconf_lig" ]]; then
        multiconf_lig=$1
      else
        qfit_usage
      fi
      shift
      ;;
    *)
      qfit_usage
      ;;
  esac
done

multiconf=${multiconf:-multiconformer_ligand_bound_with_protein.pdb}
multiconf_lig=${multiconf_lig:-multiconformer_ligand_only.pdb}

# Display relevant file information
echo "mapfile              : ${mapfile} $([[ -f ${mapfile} ]] || echo '[NOT FOUND]')";
echo "qfit unrefined model : ${multiconf} $([[ -f ${multiconf} ]] || echo '[NOT FOUND]')";
echo "qfit unrefined ligand model : ${multiconf_lig} $([[ -f ${multiconf_lig} ]] || echo '[NOT FOUND]')";


# Call Python script to scale ligand occupancies if BDC is provided
if [[ -n "$BDC_value" ]]; then
  echo "BDC provided: ${BDC_value}"
  echo "Scaling ligand occupancies by 1-BDC..."
  event_map_bdc_scaler "${multiconf}" "${multiconf_lig}" "${BDC_value}"
  
  # Use the scaled PDB file for refinement
  scaled_pdb="${multiconf%.pdb}_scaled.pdb"
  if [[ -f "${scaled_pdb}" ]]; then
    multiconf="${scaled_pdb}"
    echo "Using scaled PDB file: ${scaled_pdb}"
  else
    echo >&2 "Scaled PDB file not found. Exiting."
    exit 1
  fi
else
  echo "No BDC value provided, proceeding without occupancy scaling."
fi


echo "";
if [[ ! -f "${mapfile}" ]] || [[ ! -f "${multiconf}" ]]; then
  qfit_usage;
fi
pdb_name="${mapfile%.mtz}"
echo >&2 "PDB name is "${pdb_name}". ";
echo "${pdb_name}"


#__________________________________DETERMINE RESOLUTION AND (AN)ISOTROPIC REFINEMENT__________________________________
mtzmetadata=`phenix.mtz.dump "${pdb_name}.mtz"`
resrange=`grep "Resolution range:" <<< "${mtzmetadata}"`

echo "${resrange}"

res=`echo "${resrange}" | cut -d " " -f 4 | cut -c 1-5`
res1000=`echo $res | awk '{tot = $1*1000}{print tot }'`

if awk "BEGIN {exit !($res1000 < 1550)}"; then
  adp='adp.individual.anisotropic="not (water or element H)"'
else
  adp='adp.individual.isotropic=all'
fi

#__________________________________DETERMINE FOBS v IOBS v FP__________________________________
# List of Fo types we will check for
obstypes=("FP" "FOBS" "F-obs" "I" "IOBS" "I-obs" "F(+)" "I(+)" "FSIM" "IMEAN")

# Get amplitude fields
ampfields=`grep -E "amplitude|intensity|F\(\+\)|I\(\+\)" <<< "${mtzmetadata}"`
ampfields=`echo "${ampfields}" | awk '{$1=$1};1' | cut -d " " -f 1`

# Clear xray_data_labels variable
xray_data_labels=""

# Is amplitude an Fo?
for field in ${ampfields}; do
  # Check field in obstypes
  if [[ " ${obstypes[*]} " =~ " ${field} " ]]; then
    # Check SIGFo is in the mtz too!
    if grep -F -q -w "SIG$field" <<< "${mtzmetadata}"; then
      xray_data_labels="${field},SIG${field}";
      break
    fi
  fi
done
if [ -z "${xray_data_labels}" ]; then
  echo >&2 "Could not determine Fo field name with corresponding SIGFo in .mtz.";
  echo >&2 "Was not among "${obstypes[*]}". Please check .mtz file\!";
  exit 1;
else
  echo "data labels: ${xray_data_labels}"
  # Start writing refinement parameters into a parameter file
  echo "refinement.input.xray_data.labels=$xray_data_labels" > ${pdb_name}_refine.params
fi

#_____________________________DETERMINE R FREE FLAGS______________________________
gen_Rfree=True
rfree_label=""
rfreetypes="FREE R-free-flags"
for field in ${rfreetypes}; do
  if grep -F -q -w $field <<< "${mtzmetadata}"; then
    gen_Rfree=False;
    rfree_label=$field
    echo "Rfree column: ${field}";
    echo "refinement.input.xray_data.r_free_flags.label=${field}" >> ${pdb_name}_refine.params
    break
  fi
done
if [[ -z "${rfree_label}" ]]; then
  echo "No R-free flags found. Prepare reflections with a recorded free set first." >&2
  exit 1
fi
echo "refinement.input.xray_data.r_free_flags.generate=${gen_Rfree}" >> ${pdb_name}_refine.params

#__________________________________REMOVE DUPLICATE HET ATOMS__________________________________
remove_duplicates "${multiconf}"

# Paper-style cleanup: no occupancy redistribution before refinement.

#________________________________REMOVE TRAILING HYDROGENS___________________________________
phenix.pdbtools remove="element H" "${multiconf}.fixed"

#__________________________________GET CIF FILE__________________________________
echo "Getting the cif file with ready_set/elbow" 
phenix.ready_set hydrogens=false \
                 trust_residue_code_is_chemical_components_code=true \
                 pdb_file_name="${multiconf}.f_modified.pdb"

# If ready_set doesn't generate a ligand cif file, use elbow
if [ ! -f "${multiconf}.f_modified.ligands.cif" ]; then
  phenix.elbow "${multiconf_lig}" --output ${multiconf}.f_modified.ligands
fi

if [ ! -f "${multiconf}.f_modified.ligands.cif" ]; then
  echo "Ligand CIF generation failed" >&2
  exit 1
fi

#__________________________________FINAL REFINEMENT__________________________________

# Write refinement parameters into parameters file
echo "refinement.refine.strategy=*individual_sites *individual_adp *occupancies"  >> ${pdb_name}_refine.params
echo "output.prefix=${pdb_name}"                 >> ${pdb_name}_refine.params
echo "output.serial=2"                           >> ${pdb_name}_refine.params
echo "refinement.main.number_of_macro_cycles=5"  >> ${pdb_name}_refine.params
echo "refinement.main.nqh_flips=True"            >> ${pdb_name}_refine.params
echo "refinement.refine.${adp}"                  >> ${pdb_name}_refine.params
echo "refinement.output.write_maps=False"        >> ${pdb_name}_refine.params
echo "refinement.hydrogens.refine=riding"        >> ${pdb_name}_refine.params
echo "refinement.main.ordered_solvent=True"      >> ${pdb_name}_refine.params
echo "refinement.target_weights.optimize_xyz_weight=true"  >> ${pdb_name}_refine.params
echo "refinement.target_weights.optimize_adp_weight=true"  >> ${pdb_name}_refine.params

# Phenix 2.x uses DataManager for reflection selection; 1.x uses input.xray_data.
phenix.refine --show-defaults > "${pdb_name}_phenix_defaults.phil"
if grep -q '^data_manager {' "${pdb_name}_phenix_defaults.phil"; then
  python - "${pdb_name}_refine.params" "${mapfile}" "${xray_data_labels}" "${rfree_label}" "${gen_Rfree}" <<'PY_PARAMS'
import sys
from pathlib import Path
p, mtz, labels, free, generate = sys.argv[1:]
path = Path(p)
text = ''.join(line for line in path.read_text().splitlines(keepends=True) if not line.startswith('refinement.input.'))
text += f'data_manager.miller_array {{\n file = "{mtz}"\n'
text += f' user_selected_labels = "{labels}"\n'
if free:
    text += f' user_selected_labels = "{free}"\n'
if generate != 'False':
    raise SystemExit('No R-free flags found. Prepare a reflection file with a recorded free set before refinement.')
text += '}\n'
path.write_text(text)
PY_PARAMS
fi

# Use the detected observation/free-flag labels and refuse stale outputs.
for suffix in pdb mtz log; do
  if [[ -e "${pdb_name}_002.${suffix}" ]]; then
    echo "Refusing existing output ${pdb_name}_002.${suffix}; use a fresh directory." >&2
    exit 1
  fi
done
phenix.refine "${multiconf}.f_modified.pdb" "${pdb_name}.mtz" "${multiconf}.f_modified.ligands.cif" "${pdb_name}_refine.params"
for suffix in pdb mtz log; do
  [[ -s "${pdb_name}_002.${suffix}" ]] || { echo "Missing refinement output: $suffix" >&2; exit 1; }
done
python "$(dirname "$0")/cull_low_occupancy.py" "${pdb_name}_002.pdb" "${pdb_name}_002_cleaned.pdb"

#__________________________________NAME FINAL FILES__________________________________
cp -v "${pdb_name}_002_cleaned.pdb" "${pdb_name}_qFit_ligand.pdb"
cp -v "${pdb_name}_002.mtz" "${pdb_name}_qFit_ligand.mtz"
cp -v "${pdb_name}_002.log" "${pdb_name}_qFit_ligand.log"

#__________________________COMMENTARY FOR USER_______________________________________
if [ -f "${pdb_name}_002.pdb" ]; then
   echo ""
   echo "[qfit_final_refine_ligand] Refinement is complete."
   echo "                         Please be sure to INSPECT your refined structure, especially all new altconfs."
   echo "                         The output can be found at ${pdb_name}_qFit_ligand.(pdb|mtz|log) ."
else
   echo "Refinement did not complete."
   echo "Please check for failure reports by examining log files."
fi
