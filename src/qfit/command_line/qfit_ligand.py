"""Hierarchically build a multiconformer ligand."""

import logging
import os.path
import os
import time
from string import ascii_uppercase

import numpy as np

from qfit.command_line.common_options import get_base_argparser, load_and_scale_map
from qfit.command_line.custom_argparsers import ToggleActionFlag
from qfit import Structure, Ligand
from qfit.qfit import QFitLigand, QFitOptions
from qfit.logtools import setup_logging, log_run_info
from qfit.solvers import available_qp_solvers, available_qubo_solvers


logger = logging.getLogger(__name__)
os.environ["OMP_NUM_THREADS"] = "1"


def _apply_mode(args, options):
    """Translate --mode classical/quantum into concrete solver settings.

    The final occupancy-selection step (Step 5) differs between modes:

    --mode classical  →  CVXPYSolver as miqp_solver
                         finish_selection() calls _solve_miqp().
                         This is the original qfit-3.0 behaviour.

    --mode quantum    →  quantum/SA sampler as qubo_solver
                         _solve_qubo() runs QUBO annealing.
                         This is the qfit-quantum contribution.

    Both modes share Steps 1-4 (conformer generation, filtering, QP scoring,
    spatial refinement). finish_selection() dispatches to _solve_miqp() or
    _solve_qubo() according to the selected mode.

    Quantum mode accepts --qp-solver / --qubo-solver overrides. Classical
    mode selects the default QP solver and CVXPYSolver for MIQP.
    """
    mode = getattr(args, "mode", "classical")
    # Resolve this before checkpoint restore as well as fresh candidate generation.
    if getattr(options, "cryo_em_ligand", False):
        options._ligand_cardinality = 2

    default_qp   = next(iter(available_qp_solvers.keys()))
    default_qubo = next(iter(available_qubo_solvers.keys()))
    user_set_qubo = args.qubo_solver != default_qubo

    if mode == "classical":
        # qfit-3.0 behaviour: _solve_miqp() with CVXPYSolver + SCIP
        options.miqp_solver = "CVXPYSolver"
        options.qp_solver   = default_qp
        logger.info(
            "[mode=classical] Final step: MIQP via CVXPYSolver + SCIP "
            "(original qfit-3.0 behaviour)"
        )

    elif mode == "quantum":
        # qfit-quantum behaviour: _solve_qubo() with D-Wave / SA sampler
        if not user_set_qubo:
            options.qubo_solver = default_qubo
        logger.info(
            "[mode=quantum] Final step: QUBO sampler via qubo_solver=%s",
            options.qubo_solver,
        )

    else:
        raise ValueError(f"Unknown --mode value: {mode!r}. Choose 'classical' or 'quantum'.")

    options.mode = mode


def build_argparser():
    p = get_base_argparser(__doc__,
                           default_enable_external_clash=True,
                           default_transformer="qfit")

    p.add_argument("--resume-checkpoint", help="Resume final selection offline from saved candidates and responses; requires a new output directory")

    p.add_argument(
        "-em",
        "--cryo_em",
        action="store_true",
        dest="em",
        help="Run qFit-ligand with EM options",
    )

    p.add_argument(
        "-em_lig",
        "--cryo_em_ligand",
        action="store_true",
        help="Reduce the cardinality from 3 to 2 if using cryo-EM input map",
    )

    p.add_argument(
        "-cif",
        "--cif_file",
        type=str,
        default=None,
        help="CIF file describing the ligand",
    )
    p.add_argument(
        "selection",
        type=str,
        help="Chain, residue id, and optionally insertion code for residue in structure, e.g. A,105, or A,105:A.",
    )

    # RDKit input options
    p.add_argument(
        "-sm",
        "--smiles",
        type=str,
        required=True,
        help="SMILES string for molecule",
    )
    p.add_argument(
        "-nc",
        "--numConf",
        type=int,
        default=None,
        help="Number of RDKit conformers to generate",
    )

    p.add_argument(
        "-lb",
        "--ligand_bic",
        action="store_true",
        help="Flag to run with ligand BIC on",
    )

    p.add_argument(
        "-rr",
        "--rot_range",
        type=float,
        default=15.0,
        help="Rotation range for RDKit conformers",
    )
    p.add_argument(
        "-tr",
        "--trans_range",
        type=float,
        default=0.3,
        help="Translation range for RDKit conformers",
    )

    p.add_argument(
        "-rs",
        "--rotation_step",
        type=float,
        default=5.0,
        help="Rotation step size for RDKit conformers",
    )

    p.add_argument(
        "-flip",
        "--flip_180",
        action="store_true",
        help="Run qFit-ligand 180 degree flip sampling function",
    )

    p.add_argument(
        "--ligand_rmsd",
        dest="ligand_rmsd",
        action="store_false",
        help="Turn off Ligand RMSD cutoff",
    )

    p.add_argument(
        "-ic",
        "--intermediate-cardinality",
        default=5,
        metavar="<int>",
        type=int,
        help="Cardinality constraint used during intermediate QUBO",
    )
    p.add_argument(
        "-it",
        "--intermediate-threshold",
        default=0.01,
        metavar="<float>",
        type=float,
        help="Threshold constraint during intermediate QUBO",
    )
    p.add_argument(
        "--threshold-selection",
        dest="bic_threshold",
        action=ToggleActionFlag,
        default=True,
        help="Use BIC to select the most parsimonious QUBO threshold",
    )
    return p


def prepare_qfit_ligand(options):
    """Loads files to build a QFitLigand job."""

    # Load structure and prepare it
    structure = Structure.fromfile(options.structure)

    if not options.hydro:
        structure = structure.extract("e", "H", "!=")

    chainid, resi = options.selection.split(",")
    if ":" in resi:
        resi, icode = resi.split(":")
        residue_id = (int(resi), icode)  # pylint: disable=unused-variable
    else:
        residue_id = int(resi)  # pylint: disable=unused-variable
        icode = ""

    # Extract the ligand:
    structure_ligand = structure.extract(f"resi {resi} and chain {chainid}")

    if icode:
        structure_ligand = structure_ligand.extract("icode", icode)
    sel_str = f"resi {resi} and chain {chainid}"
    sel_str = f"not ({sel_str})"

    receptor = structure.extract(
        sel_str
    )  # selecting everything that is no the ligand of interest

    # Check which altlocs are present in the ligand. If none, take the
    # A-conformer as default.

    altlocs = sorted(list(set(structure_ligand.altloc)))
    if len(altlocs) > 1:
        try:
            altlocs.remove("")
        except ValueError:
            pass
        for altloc in altlocs[1:]:
            sel_str = f"resi {resi} and chain {chainid} and altloc {altloc}"
            sel_str = f"not ({sel_str})"
            structure_ligand = structure_ligand.extract(sel_str)
    altloc = structure_ligand.altloc[-1] if len(structure_ligand.altloc) > 0 else ""

    ligand = Ligand.from_structure(structure_ligand, options.cif_file)
    if ligand.natoms == 0:
        raise RuntimeError(
            "No atoms were selected for the ligand. Check " " the selection input."
        )

    ligand.altloc = ""
    ligand.q = 1

    os.makedirs(options.directory, exist_ok=True)
    input_ligand = os.path.abspath(os.path.join(options.directory, "ligand.pdb"))
    ligand.tofile(input_ligand)

    logger.info("Ligand atoms selected: {natoms}".format(natoms=ligand.natoms))

    # Load and process the electron density map:
    if options.omit:
        footprint = structure_ligand
    else:
        footprint = structure
    xmap = load_and_scale_map(options, footprint)
    xmap = xmap.extract(ligand.coor, padding=options.padding)
    ext = ".ccp4"

    if not np.allclose(xmap.origin, 0):
        ext = ".mrc"
    scaled_fname = os.path.join(
        options.directory, f"scaled{ext}"
    )  # this should be an option
    xmap.tofile(scaled_fname)

    job = QFitLigand(ligand, receptor, xmap, options)
    job.ligand_pdb_file = input_ligand
    return job, chainid, resi, icode, receptor


def main():
    p = build_argparser()
    args = p.parse_args()
    if args.resume_checkpoint and os.path.exists(args.directory):
        raise ValueError("Resume requires a new output directory; existing results are preserved")
    os.makedirs(args.directory, exist_ok=True)
    if not args.pdb == None:
        pdb_id = args.pdb + "_"
    else:
        pdb_id = ""
    time0 = time.time()

    # Apply the arguments to options
    options = QFitOptions()
    options.apply_command_args(args)

    # Apply --mode: set solver defaults unless the user explicitly overrode them
    _apply_mode(args, options)

    # Setup logger
    setup_logging(options=options, filename="qfit_ligand.log")
    log_run_info(options, logger)

    qfit_ligand, chainid, resi, icode, receptor = prepare_qfit_ligand(options=options)  # pylint: disable=unused-variable

    time0 = time.time()
    if args.resume_checkpoint:
        from qfit.selection_checkpoint import SelectionCheckpoint
        checkpoint = SelectionCheckpoint.open(args.resume_checkpoint, qfit_ligand)
        qfit_ligand._selection_checkpoint = checkpoint
        qfit_ligand.finish_selection()
    else:
        if options.mode == "quantum":
            options.selection_checkpoint = os.path.join(options.directory, "selection_checkpoint")
        qfit_ligand.run()
    logger.info(f"Total time: {time.time() - time0}s")

    # POST QFIT LIGAND WRITE OUTPUT
    conformers = qfit_ligand.get_conformers()
    nconformers = len(conformers)
    altloc = ""
    pdb_ext = qfit_ligand.file_ext
    multiconformer_ligand_bound = None
    for n, conformer in enumerate(conformers, start=0):
        if nconformers > 1:
            altloc = ascii_uppercase[n]
        conformer.altloc = ""
        fname = os.path.join(options.directory, f"conformer_{n}.{pdb_ext}")
        conformer.tofile(fname)
        conformer.altloc = altloc
        if not multiconformer_ligand_bound:
            multiconformer_ligand_bound = Structure.fromstructurelike(conformer.copy())
        else:
            multiconformer_ligand_bound = multiconformer_ligand_bound.combine(conformer)

    if not multiconformer_ligand_bound:
        logger.error("qFit-ligand failed to produce any valid conformers.")
        return 1

    # Print multiconformer_ligand_only as an output file
    multiconformer_ligand_only = os.path.join(
        options.directory, "multiconformer_ligand_only.pdb"
    )
    multiconformer_ligand_bound.tofile(multiconformer_ligand_only)

    # Stitch back protein and other HETATM to the multiconformer ligand output
    multiconformer_ligand_bound = receptor.combine(multiconformer_ligand_bound)
    fname = os.path.join(
        options.directory, f"{pdb_id}multiconformer_ligand_bound_with_protein.pdb"
    )
    if icode:
        fname = os.path.join(
            options.directory, f"{pdb_id}multiconformer_ligand_bound_with_protein.pdb"
        )
    multiconformer_ligand_bound.tofile(fname)
