import os
import itertools
import shutil
import subprocess
from rdkit import Chem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg, SetDihedralDeg
from rdkit.Chem.Lipinski import NumRotatableBonds, NumAliphaticRings
import logging

logger = logging.getLogger("db2_converter")

from db2_converter.utils.utils import run_external_command, exist_size, update_mol2block_from_mol
from db2_converter.utils.rdkit_gen import smifile_to_sdffile, rdkit_gen
from db2_converter.config import config

from db2_converter.utils.clash_check import ClashChecker


def get_combinations(lst):
    combinations = []
    for r in range(1, len(lst) + 1):
        for subset in itertools.combinations(lst, r):
            combination = "_".join(subset)
            combinations.append(combination)
    return combinations


available_methods = ["conformator", "bcl", "rdkit", "ccdc", "confgenx"]
available_methods = get_combinations(available_methods)


def get_num_confs_for_mol_v1(smi):
    mol = Chem.MolFromSmiles(smi)
    rb = NumAliphaticRings(mol)
    if rb <= 7:
        return 50
    elif 8 <= rb <= 12:
        return 200
    else:
        return 300


def get_num_confs_for_mol_v2(smi):
    mol = Chem.MolFromSmiles(smi)
    rot_bond_num = NumRotatableBonds(mol)
    aliphatic_ring_num = NumAliphaticRings(mol)
    limit_conf_num = (6**rot_bond_num) * (3**aliphatic_ring_num)
    return limit_conf_num


def get_num_confs_for_mol(smi):
    return get_num_confs_for_mol_v2(smi)


class rdk_params:
    def __init__(self, mol2file, name, max_conf=100, rmsd_thres=0.5):
        self.maxstep = 0  # no MMFF opt embedded in rdkit conformer generation
        self.mol2 = "conformer.TMP.fixed.mol2"
        self.template = "conformer.TMP.fixed.mol2"
        self.outmol2 = mol2file
        self.name = name
        self.no_hydrogens = False
        self.num_conformers = max_conf
        self.rmsd_threshold = rmsd_thres
        self.forcefield = "mmff94s"
        self.skipffcalc = True
        self.parallelism = 1


def conf_sample(
    samplopt,
    number,
    mol2file,
    max_conf,
    bcl_option="",
    confgenx_option="",
    reaction=False,
    RMSDThresh=0.5,
    log=logging,
):

    log = logging.getLogger("conformational sampling")
    UNICON_EXE = config["all"]["UNICON_EXE"]

    if samplopt == "conformator":
        CONF_EXE = config[samplopt]["CONF_EXE"]
        # run_external_command(
        #     f"{CONF_EXE} -i {number}.smi -o {mol2file} -q 2 -n {max_conf} --hydrogens"
        # )
        run_external_command(
            f"{CONF_EXE} -i {number}.smi -o conformer.{number}.sdf -n {max_conf} --hydrogens"
        )

    if samplopt in "bcl":
        BCLBASE = config[samplopt]["BCLBASE"]
        BCL = config[samplopt]["BCL"]
        if bcl_option:
            BCL = config[samplopt][bcl_option]
        log.info(f"BCL variant: {BCL}")
        maxIter = 8000  # as stated in BCL paper
        os.environ["PATH"] = f"{BCLBASE}:{os.environ['PATH']}"
        if "LD_LIBRARY_PATH" in os.environ.keys():
            os.environ["LD_LIBRARY_PATH"] = f"{BCLBASE}:{os.environ['LD_LIBRARY_PATH']}"
        else:
            os.environ["LD_LIBRARY_PATH"] = f"{BCLBASE}:"
        smifile_to_sdffile(f"{number}.smi", "conformer.TMP.sdf")
        run_external_command(
            f"""{BCL} -ensemble_filenames conformer.TMP.sdf \
            -generate_3D \
            -top_models {max_conf} \
            -max_iterations {maxIter} \
            -conformation_comparer SymmetryRMSD {RMSDThresh} \
            -conformers_single_file conformer.{number}.sdf \
            -cluster
            """
        )

    if samplopt == "ccdc":
        CCDC_PYTHON3 = config[samplopt]["CCDC_PYTHON3"]
        ccdc_pyscript = config[samplopt]["CCDC_pyscript"]
        node = config[samplopt]["CCDC_activate_node"]
        smifile_to_sdffile(f"{number}.smi", "conformer.TMP.sdf")
        # We get rid of fix bond torsion list since it is too restrictive...
        # TMPMOL = Chem.SDMolSupplier("conformer.TMP.sdf")[0]
        # matches = TMPMOL.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[OX1])[NX3]")) # amide match
        # fixed_torsion = ""
        # for match in matches:
        #     idx1 = match[0] + 1# C
        #     idx2 = match[-1] + 1# N
        #     fixed_torsion += f"C{idx1} N{idx2}"
        currpath = os.getcwd()
        # ccdc_command = f"ssh {node} \
            # {CCDC_PYTHON3} {ccdc_pyscript} \
        ccdc_command = f"{CCDC_PYTHON3} {ccdc_pyscript} \
            --infile {currpath}/conformer.TMP.sdf \
            --outfile {currpath}/conformer.{number}.sdf \
            --max_conf {max_conf} \
            --nthreads 1 \
            --max_unusual_torsions 2"
        # if fixed_torsion:
        #     ccdc_command += f" --lock_bond_list {fixed_torsion}"
        # Since we don't have an unlimited license, only one machine in a cluster can be activated simultaneously.
        if not node in [ "local", "localhost" ]:
            ccdc_command = f"ssh {node} " + ccdc_command
        run_external_command(ccdc_command)

    if samplopt == "confgenx":
        CONFGENX = config[samplopt]["CONFGENX"]
        SCHUTILS = config[samplopt]["SCHUTILS"]
        if confgenx_option:
            CONFGENX = config[samplopt][confgenx_option]
        log.info(f"ConfGenX variant: {CONFGENX}")
        smifile_to_sdffile(f"{number}.smi", "conformer.TMP.sdf")
        run_external_command(
            f"""{CONFGENX} \
            -profile default \
            -num_conformers {max_conf} -max_num_conformers {max_conf} \
            -auto_increase_threshold 9 -stereo 1 \
            -dont_vary_nitrogens \
            -j {number} -drop_problematic -no_cleanup -WAIT \
            conformer.TMP.sdf
            """
        )
        run_external_command(
            f"{SCHUTILS}/structconvert -imae {number}-out.maegz -osd conformer.{number}.sdf"
        )

    if samplopt == "rdkit":
        one_rdk_params = rdk_params(
            mol2file=mol2file, name=number, max_conf=max_conf, rmsd_thres=RMSDThresh
        )
        rdkit_gen(one_rdk_params, log=log)
    
    if not exist_size(f"conformer.{number}.sdf") and not exist_size(mol2file):
        return # generation failed, jump outside to report failure

    if samplopt != "rdkit":
        run_external_command(f"{UNICON_EXE} -i conformer.{number}.sdf -o {mol2file}", stderr=subprocess.DEVNULL)

def rdkit_prep(number, mol2file):
    UNICON_EXE = config["all"]["UNICON_EXE"]
    smifile_to_sdffile(f"{number}.smi", "conformer.TMP.sdf")
    run_external_command(f"{UNICON_EXE} -i conformer.TMP.sdf -o conformer.TMP.mol2", stderr=subprocess.DEVNULL)

    shutil.move("conformer.TMP.mol2", "tmp0.mol2")
    shutil.copy("tmp0.mol2", mol2file)


def reaction_sample(in_mol2lines_List, chem_color_dict={}):
    mols = [ 
        # Chem.MolFromMol2Block("".join(mol2lines), removeHs=False)
        Chem.MolFromMol2Block(mol2block, removeHs=False) # actually, in_mol2lines_List contains mol2blocks instead of mol2lines, after fixmol2
        for mol2block in in_mol2lines_List
    ]
    rot_bond_idxs = []
    mol0 = mols[0]
    ri = mol0.GetRingInfo()

    clashchecker = ClashChecker(
        mol = mol0,
        config = "mol_trunc"
    )

    # identify the rotatable bond
    for atomJd in chem_color_dict:
        atomJ = mol0.GetAtomWithIdx(atomJd)
        if chem_color_dict[atomJd] in range(1,21): # reagent color
            for atomI in atomJ.GetNeighbors():
                atomId = atomI.GetIdx()
                if atomId in chem_color_dict: # reaction group side
                    break
            for atomK in atomJ.GetNeighbors(): # linking side
                atomKd = atomK.GetIdx()
                if ri.AreAtomsInSameRing(atomJd, atomKd): # rotatable bond on the ring, hard to rotate independently
                    continue
                if atomKd not in chem_color_dict and atomK.GetSymbol() != "H":
                    for atomL in atomK.GetNeighbors():
                        atomLd = atomL.GetIdx()
                        if atomLd != atomJd:
                            rot_bond_idxs.append([atomId,atomJd,atomKd,atomLd])
                            break
                    # break

    logger.info(f">>> rot_bond_idxs: {rot_bond_idxs}")

    rot_step = 2
    rot_max = 4
    rot_offsets = list(range(-rot_max, rot_max + 1, rot_step))
    logger.info(f">>> Increase reagent sampling by {len(rot_offsets)**len(rot_bond_idxs)}x...")

    logger.info(f">>> Intramolecular clash check through PoseBusters...")
    mutate_mols = []
    for mol in mols:
        conf = mol.GetConformer()
        initial_degs = []
        for rot_bond in rot_bond_idxs:
            atomId, atomJd, atomKd, atomLd = rot_bond
            initial_deg = GetDihedralDeg(conf, atomId, atomJd, atomKd, atomLd)
            initial_degs.append(initial_deg)
        for rot_combo in itertools.product(rot_offsets, repeat=len(rot_bond_idxs)):
            new_mol = Chem.Mol(mol)
            new_conf = new_mol.GetConformer()
            for i, rot_bond in enumerate(rot_bond_idxs):
                atomId, atomJd, atomKd, atomLd = rot_bond
                deg = initial_degs[i] + rot_combo[i]
                SetDihedralDeg(new_conf, atomId, atomJd, atomKd, atomLd, deg)
            # check clash through PoseBusters
            if clashchecker.check(new_mol):
                mutate_mols.append(new_mol)

    # Convert back mutate_mols to out_mol2lines_List
    first_mol2block = in_mol2lines_List[0]
    first_mol2lines = [ line + "\n" for line in first_mol2block.split("\n") ]
    out_mol2lines_List = [
        update_mol2block_from_mol(first_mol2lines, mol)
        for mol in mutate_mols
    ]
    logger.info(f">>> {len(out_mol2lines_List)} confs were successfully expanded from {len(in_mol2lines_List)}.")

    return out_mol2lines_List
