import itertools
import os
import re
import tempfile
from operator import itemgetter

import numpy as np
from openbabel import pybel
from openbabel.openbabel import OBResidue

from plip.basic import config, logger
from plip.basic.supplemental import centroid, tilde_expansion, tmpfile, classify_by_name
from plip.basic.supplemental import cluster_doubles, is_lig, normalize_vector, vector, ring_is_planar
from plip.basic.supplemental import extract_pdbid, read_pdb, create_folder_if_not_exists, canonicalize
from plip.basic.supplemental import read, nucleotide_linkage, sort_members_by_importance
from plip.basic.supplemental import whichchain, whichrestype, whichresnumber, euclidean3d, int32_to_negative
from plip.basic.supplemental import residue_belongs_to_receptor
from plip.basic.supplemental import LigandMember, Region, RegionPair
from plip.structure.detection import halogen, pication, water_bridges, metal_complexation
from plip.structure.detection import hydrophobic_interactions, pistacking, hbonds, saltbridge
from plip.structure.records import (
    AromaticRing,
    Coordinate,
    CovalentLink,
    HalogenBondAcceptor,
    HalogenBondDonor,
    HydrogenBond,
    HydrogenBondAcceptor,
    HydrogenBondDonor,
    HydrophobicAtom,
    HydrophobicInteraction,
    LigandCharge,
    LigandMetalBinding,
    LigandRecord,
    MetalAtom,
    PiCationInteraction,
    PiStack,
    ProteinCharge,
    ProteinMetalBinding,
    SaltBridge,
    WaterBridge,
    WaterMolecule,
)

logger = logger.get_logger()


# Standard amino-acid charge atoms used by PLIP's residue-based model.
# This does not determine protonation or validate residue chemistry.
_MMCIF_CHARGE_ATOMS = {
    "ARG": frozenset(("NE", "NH1", "NH2")),
    "HIS": frozenset(("ND1", "NE2")),
    "LYS": frozenset(("NZ",)),
    "ASP": frozenset(("OD1", "OD2")),
    "GLU": frozenset(("OE1", "OE2")),
}


def _is_charge_sidechain_atom(residue, atom, direct_cif):
    """Select a standard residue's charge atom for the input format."""
    if not direct_cif:
        return residue.GetAtomProperty(atom, 8)

    residue_name = residue.GetName().strip().upper()
    atom_name = residue.GetAtomID(atom).strip().upper()
    return atom_name in _MMCIF_CHARGE_ATOMS.get(residue_name, ())


# Candidate atoms for standard amino acids in direct mmCIF input.
# Names alone do not establish protonation or actual metal coordination.
_MMCIF_METAL_SIDECHAIN_ATOMS = {
    "ASP": frozenset(("OD1", "OD2")),
    "GLU": frozenset(("OE1", "OE2")),
    "SER": frozenset(("OG",)),
    "THR": frozenset(("OG1",)),
    "TYR": frozenset(("OH",)),
    "HIS": frozenset(("ND1", "NE2")),
    "CYS": frozenset(("SG",)),
}

_STANDARD_AMINO_ACIDS = frozenset((
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY",
    "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER",
    "THR", "TRP", "TYR", "VAL",
))


def _is_metal_sidechain_atom(residue, atom, direct_cif):
    if not direct_cif:
        return residue.GetAtomProperty(atom, 8)
    name = residue.GetName().strip().upper()
    atom_name = residue.GetAtomID(atom).strip().upper()
    return atom_name in _MMCIF_METAL_SIDECHAIN_ATOMS.get(name, ())


def _is_metal_mainchain_atom(residue, atom, direct_cif):
    if not direct_cif:
        return residue.GetAtomProperty(atom, 2)
    name = residue.GetName().strip().upper()
    atom_name = residue.GetAtomID(atom).strip().upper()
    return (
        name in _STANDARD_AMINO_ACIDS
        and atom_name in ("O", "OXT")
    )


def _is_nucleic_phosphate_atom(residue, atom, direct_cif):
    """Backbone phosphorus of a nucleotide. Open Babel's residue-atom
    properties are not reliable for mmCIF input, so direct mmCIF uses the
    element (the caller already checks the residue name)."""
    if not direct_cif:
        return residue.GetAtomProperty(atom, 9)
    return atom.GetAtomicNum() == 15


def _refine_binding_site(
    bs_atoms: list[pybel.Atom],
    ligand_atoms: list[pybel.Atom],
    cutoff: float,
) -> tuple[list[pybel.Atom], dict[str, tuple[float, str]]]:
    """Select the atoms within the cutoff of the ligand and get the minimum distance of each residue.

    The minimum distances map residue number and chain to (distance, residue type) and
    include residues beyond the cutoff.
    """
    lig_x, lig_y, lig_z = np.array([lig_atom.coords for lig_atom in ligand_atoms]).T
    bs_atoms_refined = []
    min_dist = {}

    for r in bs_atoms:
        bs_res_id = ''.join([str(whichresnumber(r)), whichchain(r)])
        x, y, z = r.coords
        # Distance to the closest ligand atom
        distance = np.sqrt((x - lig_x) ** 2 + (y - lig_y) ** 2 + (z - lig_z) ** 2).min()
        if bs_res_id not in min_dist or min_dist[bs_res_id][0] > distance:
            min_dist[bs_res_id] = (distance, whichrestype(r))
        if distance <= cutoff:
            bs_atoms_refined.append(r)

    return bs_atoms_refined, min_dist

class PDBParser:
    def __init__(self, pdbpath: str, as_string: bool) -> None:
        self.as_string = as_string
        self.pdbpath = pdbpath
        self.num_fixed_lines = 0
        self.covlinkage = CovalentLink
        self.pdb_file_was_corrected = False
        self.proteinmap, self.modres, self.covalent, self.altconformations, self.corrected_pdb = self.parse_pdb()

    def parse_pdb(self) -> tuple[dict[int, int], set[str], list[CovalentLink], list[int], str]:
        """Extracts additional information from PDB files.
        I. When reading in a PDB file, OpenBabel numbers ATOMS and HETATOMS continously.
        In PDB files, TER records are also counted, leading to a different numbering system.
        This functions reads in a PDB file and provides a mapping as a dictionary.
        II. Additionally, it returns a list of modified residues.
        III. Furthermore, covalent linkages between ligands and protein residues/other ligands are identified
        IV. Alternative conformations
        """
        if self.as_string:
            fil = self.pdbpath.rstrip('\n').split('\n')  # Removing trailing newline character
        else:
            f = read(self.pdbpath)
            fil = f.readlines()
            f.close()
        corrected_lines = []
        i, j = 0, 0  # idx and PDB numbering
        d = {}
        modres = set()
        covalent = []
        alt = []
        previous_ter = False

        model_dict = {0: list()}
        # Standard without fixing
        if not config.NOFIX:
            if not config.PLUGIN_MODE:
                lastnum = 0  # Atom numbering (has to be consecutive)
                other_models = False
                # Model 0 stores header and similar additional data
                # or the full file if no MODEL entries exist in the file
                current_model = 0
                for line in fil:
                    corrected_line, newnum = self.fix_pdbline(line, lastnum)
                    if corrected_line is not None:
                        if corrected_line.startswith('MODEL'):
                            # reset atom number when new model is encountered
                            lastnum = 0
                            try:  # Get number of MODEL (1,2,3)
                                model_num = int(corrected_line[10:14])
                                # initialize storage for new model
                                model_dict[model_num] = list()
                                current_model = model_num
                                if model_num > 1:  # MODEL 2,3,4 etc.
                                    other_models = True
                            except ValueError:
                                logger.debug(f'ignoring invalid MODEL entry: {corrected_line}')
                        else:
                            lastnum = newnum
                        model_dict[current_model].append(corrected_line)
                # select model
                try:
                    if other_models:
                        logger.info(f'selecting model {config.MODEL} for analysis')
                    corrected_pdb = ''.join(model_dict[0])
                    self.pdb_file_was_corrected = True
                    corrected_lines = model_dict[0]
                    if current_model > 0:
                        corrected_pdb += ''.join(model_dict[config.MODEL])
                        corrected_lines += model_dict[config.MODEL]
                except KeyError:
                    corrected_pdb = ''.join(model_dict[1])
                    self.pdb_file_was_corrected = True
                    corrected_lines = model_dict[1]
                    config.MODEL = 1
                    logger.warning('invalid model number specified, using first model instead')
            else:
                corrected_pdb = self.pdbpath
                corrected_lines = fil
        else:
            corrected_pdb = self.pdbpath
            corrected_lines = fil

        for line in corrected_lines:
            if line.startswith(("ATOM", "HETATM")):
                # Retrieve alternate conformations
                atomid, location = int(line[6:11]), line[16]
                location = 'A' if location == ' ' else location
                if location != 'A':
                    alt.append(atomid)

                if not previous_ter:
                    i += 1
                    j += 1
                else:
                    i += 1
                    j += 2
                d[i] = j
                previous_ter = False
            # Numbering Changes at TER records
            if line.startswith("TER"):
                previous_ter = True
            # Get modified residues
            if line.startswith("MODRES"):
                modres.add(line[12:15].strip())
            # Get covalent linkages between ligands
            if line.startswith("LINK"):
                covalent.append(self.get_linkage(line))
        return d, modres, covalent, alt, corrected_pdb

    def fix_pdbline(self, pdbline: str, lastnum: int) -> tuple[str | None, int]:
        """Fix a PDB line if information is missing."""
        pdbqt_conversion = {
            "HD": "H", "HS": "H", "NA": "N",
            "NS": "N", "OA": "O", "OS": "O", "SA": "S"}
        fixed = False
        new_num = 0
        forbidden_characters = "[^a-zA-Z0-9_]"
        pdbline = pdbline.strip('\n')
        # Some MD / Docking tools produce empty lines, leading to segfaults
        if len(pdbline.strip()) == 0:
            self.num_fixed_lines += 1
            return None, lastnum
        if len(pdbline) > 100:  # Should be 80 long
            self.num_fixed_lines += 1
            return None, lastnum
        # TER Entries also have continuing numbering, consider them as well
        if pdbline.startswith('TER'):
            if not pdbline[6:11]:  # pdb files saved from PyMol skip the number in TER entries
                new_num = lastnum
            else:
                new_num = lastnum + 1
        if pdbline.startswith('ATOM'):
            new_num = lastnum + 1
            current_num = int(pdbline[6:11])
            resnum = pdbline[22:27].strip()
            resname = pdbline[17:21].strip()
            # Invalid residue number
            try:
                int(resnum)
            except ValueError:
                pdbline = pdbline[:22] + '   0 ' + pdbline[27:]
                fixed = True
            # Invalid characters in residue name
            if re.match(forbidden_characters, resname.strip()):
                pdbline = pdbline[:17] + 'UNK ' + pdbline[21:]
                fixed = True
            if lastnum + 1 != current_num:
                pdbline = pdbline[:6] + (5 - len(str(new_num))) * ' ' + str(new_num) + ' ' + pdbline[12:]
                fixed = True
            # No chain assigned
            if pdbline[21] == ' ':
                pdbline = pdbline[:21] + 'A' + pdbline[22:]
                fixed = True
            if pdbline.endswith('H'):
                self.num_fixed_lines += 1
                return None, lastnum
            # Sometimes, converted PDB structures contain PDBQT atom types. Fix that.
            for pdbqttype in pdbqt_conversion:
                # An ion whose residue name equals the type (NA, OS) is a
                # real element, not a PDBQT atom type (NA -> N, OS -> O).
                if pdbline.strip().endswith(pdbqttype) and pdbline[17:20].strip() != pdbqttype:
                    pdbline = pdbline.strip()[:-2] + ' ' + pdbqt_conversion[pdbqttype] + '\n'
                    self.num_fixed_lines += 1
        if pdbline.startswith('HETATM'):
            new_num = lastnum + 1
            try:
                current_num = int(pdbline[6:11])
            except ValueError:
                current_num = None
                logger.debug(f'invalid HETATM entry: {pdbline}')
            if lastnum + 1 != current_num:
                pdbline = pdbline[:6] + (5 - len(str(new_num))) * ' ' + str(new_num) + ' ' + pdbline[12:]
                fixed = True
            # No chain assigned or number assigned as chain
            if pdbline[21] == ' ':
                pdbline = pdbline[:21] + 'Z' + pdbline[22:]
                fixed = True
            # No residue number assigned
            if pdbline[23:26] == '   ':
                pdbline = pdbline[:23] + '999' + pdbline[26:]
                fixed = True
            # Non-standard Ligand Names
            ligname = pdbline[17:21].strip()
            if len(ligname) > 3:
                pdbline = pdbline[:17] + ligname[:3] + ' ' + pdbline[21:]
                fixed = True
            if re.match(forbidden_characters, ligname.strip()):
                pdbline = pdbline[:17] + 'LIG ' + pdbline[21:]
                fixed = True
            if len(ligname.strip()) == 0:
                pdbline = pdbline[:17] + 'LIG ' + pdbline[21:]
                fixed = True
            if pdbline.endswith('H'):
                self.num_fixed_lines += 1
                return None, lastnum
            # Sometimes, converted PDB structures contain PDBQT atom types. Fix that.
            for pdbqttype in pdbqt_conversion:
                # An ion whose residue name equals the type (NA, OS) is a
                # real element, not a PDBQT atom type (NA -> N, OS -> O).
                if pdbline.strip().endswith(pdbqttype) and pdbline[17:20].strip() != pdbqttype:
                    pdbline = pdbline.strip()[:-2] + ' ' + pdbqt_conversion[pdbqttype] + ' '
                    self.num_fixed_lines += 1
        self.num_fixed_lines += 1 if fixed else 0
        return pdbline + '\n', max(new_num, lastnum)

    def get_linkage(self, line: str) -> CovalentLink:
        """Get the linkage information from a LINK entry PDB line."""
        conf1, id1, chain1, pos1 = line[16].strip(), line[17:20].strip(), line[21].strip(), int(line[22:26])
        conf2, id2, chain2, pos2 = line[46].strip(), line[47:50].strip(), line[51].strip(), int(line[52:56])
        return self.covlinkage(id1=id1, chain1=chain1, pos1=pos1, conf1=conf1,
                               id2=id2, chain2=chain2, pos2=pos2, conf2=conf2)


class LigandFinder:
    def __init__(
        self,
        proteincomplex: pybel.Molecule,
        altconf: list[int],
        modres: set[str],
        covalent: list[CovalentLink],
        mapper: "Mapper",
    ) -> None:
        self.lignames_all = None
        self.lignames_kept = None
        self.water = None
        self.proteincomplex = proteincomplex
        self.altconformations = altconf
        self.modresidues = modres
        self.covalent = covalent
        self.mapper = mapper
        self.ligands = self.getligs()
        self.excluded = sorted(list(self.lignames_all.difference(set(self.lignames_kept))))

    def getpeptides(self, chain: str) -> LigandRecord | None:
        """If peptide ligand chains are defined via the command line options,
        try to extract the underlying ligand formed by all residues in the
        given chain without water
        """
        # All residues from chain
        if config.KEEPMOD:
            all_from_chain = [o for o in pybel.ob.OBResidueIter(
                self.proteincomplex.OBMol) if o.GetChain() == chain and (not self.is_het_residue(o) or
                                                                         o.GetName() in self.modresidues)]
        else:
            all_from_chain = [o for o in pybel.ob.OBResidueIter(
                self.proteincomplex.OBMol) if o.GetChain() == chain and not self.is_het_residue(o)]
        if len(all_from_chain) == 0:
            return None
        else:
            non_water = [o for o in all_from_chain if not o.GetResidueProperty(9)]
            ligand = self.extract_ligand(non_water)
            return ligand

    def getregion(self, ligand_region: Region, bs_region: Region | None = None) -> LigandRecord | None:
        all_from_region = []
        for chain, residue_numbers in ligand_region.items():
            if config.KEEPMOD:
                residues = [
                    res for res in pybel.ob.OBResidueIter(
                        self.proteincomplex.OBMol) if (
                            res.GetChain() == chain and
                            res.GetNum() in residue_numbers and
                            (not self.is_het_residue(res) or res.GetName() in self.modresidues)
                    )
                ]
            else:
                residues = [
                    res for res in pybel.ob.OBResidueIter(
                        self.proteincomplex.OBMol) if (
                            res.GetChain() == chain and
                            res.GetNum() in residue_numbers and not
                            self.is_het_residue(res)
                    )
                ]
            all_from_region.extend(residues)
        if len(all_from_region) == 0:
            return None
        else:
            non_water = [res for res in all_from_region if not res.GetResidueProperty(9)]  # 9 is water
            ligand = self.extract_ligand(non_water, regions=(ligand_region, bs_region))
            return ligand

    def getligs(self) -> list[LigandRecord]:
        """Get all ligands from a PDB file and prepare them for analysis.
        Returns all non-empty ligands.
        """

        if config.PEPTIDES == [] and config.INTRA is None and config.CHAINS is None and config.REGIONS is None:
            # Extract small molecule ligands (default)
            ligands = []

            # Filter for ligands using lists
            ligand_residues, self.lignames_all, self.water = self.filter_for_ligands()

            all_res_dict = {(a.GetName(), a.GetChain(), a.GetNum()): a for a in ligand_residues}
            self.lignames_kept = list(set([a.GetName() for a in ligand_residues]))

            if not config.BREAKCOMPOSITE:
                #  Update register of covalent links with those between DNA/RNA subunits
                self.covalent += nucleotide_linkage(all_res_dict)
                #  Find fragment linked by covalent bonds
                res_kmers = self.identify_kmers(all_res_dict)
            else:
                res_kmers = [[a, ] for a in ligand_residues]
            logger.debug(f'{len(res_kmers)} ligand kmer(s) detected for closer inspection')
            for kmer in res_kmers:  # iterate over all ligands and extract molecules + information
                if len(kmer) > config.MAX_COMPOSITE_LENGTH:
                    logger.debug(
                        f'ligand kmer(s) filtered out with a length of {len(kmer)} fragments ({config.MAX_COMPOSITE_LENGTH} allowed)')
                else:
                    ligands.append(self.extract_ligand(kmer))

        else:
            # Extract peptides from given chains
            self.water = [o for o in pybel.ob.OBResidueIter(self.proteincomplex.OBMol) if o.GetResidueProperty(9)]
            if config.PEPTIDES:
                peptide_ligands = [self.getpeptides(chain) for chain in config.PEPTIDES]

            #Todo: Validate change here... Do we want to combine multiple chains to a single ligand?
            # if yes can be easily added to the getpeptides function by flatten the resulting list - Philipp
            elif config.REGIONS:
                # regions are defined by tuples of dictionaries in which first dictionary defines the ligand
                # and second dictionary defines the receptor
                peptide_ligands = []
                for lig_rec in config.REGIONS:
                    peptide_ligands.append(self.getregion(lig_rec[0], lig_rec[1]))
            elif config.CHAINS:
                # chains is defined as list of list e.g. [['A'], ['B', 'C']] in which second list contains the
                # ligand chains and the first one should be the receptor
                peptide_ligands = [self.getpeptides(chain) for chain in config.CHAINS[1]]

            elif config.INTRA is not None:
                peptide_ligands = [self.getpeptides(config.INTRA), ]

            ligands = [p for p in peptide_ligands if p is not None]
            self.covalent, self.lignames_kept, self.lignames_all = [], [], set()

        return [lig for lig in ligands if len(lig.mol.atoms) != 0]

    def extract_ligand(self, kmer: list[OBResidue], regions: RegionPair | None = None) -> LigandRecord:
        """Extract the ligand by copying atoms and bonds and assign all information necessary for later steps."""
        members = [(res.GetName(), res.GetChain(), int32_to_negative(res.GetNum())) for res in kmer]
        members = sort_members_by_importance(members)
        rname, rchain, rnum = members[0]
        logger.debug(f'finalizing extraction for ligand {rname}:{rchain}:{rnum} with {len(kmer)} elements')
        names = [x[0] for x in members]
        longname = '-'.join([x[0] for x in members])

        if config.PEPTIDES or config.CHAINS or config.REGIONS:
            ligtype = 'PEPTIDE'
        elif config.INTRA is not None:
            ligtype = 'INTRA'
        else:
            # Classify a ligand by its HETID(s)
            ligtype = classify_by_name(names)
        logger.debug(f'ligand classified as {ligtype}')

        hetatoms = dict()
        for obresidue in kmer:
            cur_hetatoms = {obatom.GetIdx(): obatom for obatom in pybel.ob.OBResidueAtomIter(obresidue) if
                            obatom.GetAtomicNum() != 1}
            if not config.ALTLOC:
                # remove alternative conformations (standard -> True)
                ids_to_remove = [atom_id for atom_id in cur_hetatoms.keys() if
                                 self.mapper.mapid(atom_id, mtype='protein', to='internal') in self.altconformations]
                for atom_id in ids_to_remove:
                    del cur_hetatoms[atom_id]
            hetatoms.update(cur_hetatoms)
        logger.debug(f'hetero atoms determined (n={len(hetatoms)})')

        # create a new ligand molecule representing any k-mer linked structures
        lig = pybel.ob.OBMol()
        # create bit vector with 1 for all ligand atoms and 0 for all others
        atomsBitVec = pybel.ob.OBBitVec(self.proteincomplex.OBMol.NumAtoms())
        for atomidx in hetatoms.keys():
            atomsBitVec.SetBitOn(atomidx)
        # safe substructure defined by those atoms to previously empty lig
        self.proteincomplex.OBMol.CopySubstructure(lig, atomsBitVec, None, 0)

        ##############################################################
        # map the old atom idx of OBMol to the new idx of the ligand #
        ##############################################################

        newidx = dict(zip(sorted(hetatoms.keys()), [obatom.GetIdx() for obatom in pybel.ob.OBMolAtomIter(lig)]))
        mapold = dict(zip(newidx.values(), newidx))

        lig = pybel.Molecule(lig)

        # For kmers, the representative ids are chosen (first residue of kmer)
        lig.data.update({'Name': rname, 'Chain': rchain, 'ResNr': rnum})

        # Check if a negative residue number is represented as a 32 bit integer
        if rnum > 10 ** 5:
            rnum = int32_to_negative(rnum)

        lig.title = ':'.join((rname, rchain, str(rnum)))

        if config.REGIONS:
            lig_idx = config.REGIONS.index(regions)
            lig.title = ':'.join((rname, rchain, str(rnum), str(lig_idx)))

        self.mapper.ligandmaps[lig.title] = mapold
        logger.debug('renumerated molecule generated')

        if not config.NOPDBCANMAP and not config.CHAINS:
            atomorder = canonicalize(lig)
        else:
            atomorder = None

        can_to_pdb = {}
        if atomorder is not None:
            can_to_pdb = {atomorder[key - 1]: mapold[key] for key in mapold}

        ligand = LigandRecord(mol=lig, hetid=rname, chain=rchain, position=rnum, water=self.water,
                              members=members, longname=longname, type=ligtype, atomorder=atomorder,
                              can_to_pdb=can_to_pdb, regions=regions)
        return ligand

    @staticmethod
    def is_het_residue(obres: OBResidue) -> bool:
        """Given an OBResidue, determines if the residue is indeed a possible ligand
        in the PDB file"""
        if not obres.GetResidueProperty(0):
            # If the residue is NOT amino (0)
            # It can be amino_nucleo, coenzme, ion, nucleo, protein, purine, pyrimidine, solvent
            # In these cases, it is a ligand candidate
            return True
        else:
            # Here, the residue is classified as amino
            # Amino acids can still be ligands, so we check for HETATM entries
            # Only residues with at least one HETATM entry are processed as ligands
            het_atoms = []
            for atm in pybel.ob.OBResidueAtomIter(obres):
                het_atoms.append(obres.IsHetAtom(atm))
            if True in het_atoms:
                return True
        return False

    def filter_for_ligands(self) -> tuple[list[OBResidue], set[str], list[OBResidue]]:
        """Given an OpenBabel Molecule, get all ligands, their names, and water"""

        candidates1 = [o for o in pybel.ob.OBResidueIter(
            self.proteincomplex.OBMol) if not o.GetResidueProperty(9) and self.is_het_residue(o)]

        if config.DNARECEPTOR:  # If DNA is the receptor, don't consider DNA as a ligand
            candidates1 = [res for res in candidates1 if res.GetName() not in config.DNA + config.RNA]
        all_lignames = set([a.GetName() for a in candidates1])

        water = [o for o in pybel.ob.OBResidueIter(self.proteincomplex.OBMol) if o.GetResidueProperty(9)]
        # Filter out non-ligands
        if not config.KEEPMOD:  # Keep modified residues as ligands
            candidates2 = [a for a in candidates1 if is_lig(a.GetName()) and a.GetName() not in self.modresidues]
        else:
            candidates2 = [a for a in candidates1 if is_lig(a.GetName())]
        logger.debug(f'{len(candidates2)} ligand(s) after first filtering step')

        ############################################
        # Filtering by counting and artifacts list #
        ############################################
        artifacts = []
        unique_ligs = set(a.GetName() for a in candidates2)
        for ulig in unique_ligs:
            # Discard if appearing 15 times or more and is possible artifact
            if ulig in config.biolip_list and [a.GetName() for a in candidates2].count(ulig) >= 15:
                artifacts.append(ulig)

        selected_ligands = [a for a in candidates2 if a.GetName() not in artifacts]

        return selected_ligands, all_lignames, water

    def identify_kmers(self, residues: dict[tuple[str, str, int], OBResidue]) -> list[list[OBResidue]]:
        """Using the covalent linkage information, find out which fragments/subunits form a ligand."""

        # Remove all those not considered by ligands and pairings including alternate conformations
        ligdoubles = [[(link.id1, link.chain1, link.pos1),
                       (link.id2, link.chain2, link.pos2)] for link in
                      [c for c in self.covalent if c.id1 in self.lignames_kept and c.id2 in self.lignames_kept
                       and c.conf1 in ['A', ''] and c.conf2 in ['A', '']
                       and (c.id1, c.chain1, c.pos1) in residues
                       and (c.id2, c.chain2, c.pos2) in residues]]
        kmers = cluster_doubles(ligdoubles)
        if not kmers:  # No ligand kmers, just normal independent ligands
            return [[residues[res]] for res in residues]

        else:
            # res_kmers contains clusters of covalently bound ligand residues (kmer ligands)
            res_kmers = [[residues[res] for res in kmer] for kmer in kmers]

            # In this case, add other ligands which are not part of a kmer
            in_kmer = []
            for res_kmer in res_kmers:
                for res in res_kmer:
                    in_kmer.append((res.GetName(), res.GetChain(), res.GetNum()))
            for res in residues:
                if res not in in_kmer:
                    newres = [residues[res], ]
                    res_kmers.append(newres)
            return res_kmers


class Mapper:
    """Provides functions for mapping atom IDs in the correct way"""

    def __init__(self) -> None:
        self.proteinmap = None  # Map internal atom IDs of protein residues to original PDB Atom IDs
        self.ligandmaps = {}  # Map IDs of new ligand molecules to internal IDs (or PDB IDs?)
        self.original_structure = None

    def mapid(
        self,
        idx: int,
        mtype: str,
        bsid: str | None = None,
        to: str = 'original',
    ) -> int | None:  # Mapping to original IDs is standard for ligands
        if mtype == 'reversed':  # Needed to map internal ID back to original protein ID
            return self.reversed_proteinmap[idx]
        if mtype == 'protein':
            return self.proteinmap[idx]
        elif mtype == 'ligand':
            if to == 'internal':
                return self.ligandmaps[bsid][idx]
            elif to == 'original':
                return self.proteinmap[self.ligandmaps[bsid][idx]]

    def id_to_atom(self, idx: int) -> pybel.Atom:
        """Returns the atom for a given original ligand ID.
        To do this, the ID is mapped to the protein first and then the atom returned.
        """
        mapped_idx = self.mapid(idx, 'reversed')
        return pybel.Atom(self.original_structure.GetAtom(mapped_idx))


class Mol:
    def __init__(self, altconf: list[int], mapper: "Mapper", mtype: str, bsid: str | None) -> None:
        self.mtype = mtype
        self.bsid = bsid
        self.rings = None
        self.hydroph_atoms = None
        self.charged = None
        self.hbond_don_atom_pairs = None
        self.hbond_acc_atoms = None
        self.altconf = altconf
        self.Mapper = mapper

    def hydrophobic_atoms(self, all_atoms: list[pybel.Atom]) -> list[HydrophobicAtom]:
        """Select all carbon atoms which have only carbons and/or hydrogens as direct neighbors."""
        atom_set = []
        atm = [a for a in all_atoms if a.atomicnum == 6 and set([natom.GetAtomicNum() for natom
                                                                 in pybel.ob.OBAtomAtomIter(a.OBAtom)]).issubset(
            {1, 6})]
        for atom in atm:
            orig_idx = self.Mapper.mapid(atom.idx, mtype=self.mtype, bsid=self.bsid)
            orig_atom = self.Mapper.id_to_atom(orig_idx)
            if atom.idx not in self.altconf:
                atom_set.append(HydrophobicAtom(atom=atom, orig_atom=orig_atom, orig_idx=orig_idx))
        return atom_set

    def find_hba(self, all_atoms: list[pybel.Atom]) -> list[HydrogenBondAcceptor]:
        """Find all possible hydrogen bond acceptors"""
        a_set = []
        for atom in all_atoms:
            if atom.atomicnum not in [9, 17, 35, 53] and atom.idx not in self.altconf:  # Exclude halogen atoms
                a_orig_idx = self.Mapper.mapid(atom.idx, mtype=self.mtype, bsid=self.bsid)
                a_orig_atom = self.Mapper.id_to_atom(a_orig_idx)
                if a_orig_atom.OBAtom.IsHbondAcceptor():
                    a_set.append(HydrogenBondAcceptor(
                        a=atom, a_orig_atom=a_orig_atom, a_orig_idx=a_orig_idx, type='regular'))
        a_set = sorted(a_set, key=lambda x: x.a_orig_idx)
        return a_set

    def find_hbd(
        self,
        all_atoms: list[pybel.Atom],
        hydroph_atoms: list[HydrophobicAtom],
    ) -> list[HydrogenBondDonor]:
        """Find all possible strong and weak hydrogen bonds donors (all hydrophobic C-H pairings)"""
        donor_pairs = []
        for donor in [a for a in all_atoms if a.OBAtom.IsHbondDonor() and a.idx not in self.altconf]:
            for adj_atom in [a for a in pybel.ob.OBAtomAtomIter(donor.OBAtom) if a.IsHbondDonorH()]:
                d_orig_idx = self.Mapper.mapid(donor.idx, mtype=self.mtype, bsid=self.bsid)
                d_orig_atom = self.Mapper.id_to_atom(d_orig_idx)
                donor_pairs.append(HydrogenBondDonor(
                    d=donor, d_orig_atom=d_orig_atom, d_orig_idx=d_orig_idx,
                    h=pybel.Atom(adj_atom), type='regular'))
        for carbon in hydroph_atoms:
            for adj_atom in [a for a in pybel.ob.OBAtomAtomIter(carbon.atom.OBAtom) if a.GetAtomicNum() == 1]:
                d_orig_idx = self.Mapper.mapid(carbon.atom.idx, mtype=self.mtype, bsid=self.bsid)
                d_orig_atom = self.Mapper.id_to_atom(d_orig_idx)
                donor_pairs.append(HydrogenBondDonor(
                    d=carbon, d_orig_atom=d_orig_atom,
                    d_orig_idx=d_orig_idx, h=pybel.Atom(adj_atom), type='weak'))
        donor_pairs = sorted(donor_pairs, key=lambda x: (x.d_orig_idx, x.h.idx))
        return donor_pairs

    def find_rings(self, mol: pybel.Molecule, all_atoms: list[pybel.Atom]) -> list[AromaticRing]:
        """Find rings and return only aromatic.
        Rings have to be sufficiently planar OR be detected by OpenBabel as aromatic."""
        rings = []
        aromatic_amino = ['TYR', 'TRP', 'HIS', 'PHE']
        ring_candidates = mol.OBMol.GetSSSR()
        logger.debug(f'number of aromatic ring candidates: {len(ring_candidates)}')
        # Check here first for ligand rings not being detected as aromatic by Babel and check for planarity
        for ring in ring_candidates:
            r_atoms = [a for a in all_atoms if ring.IsMember(a.OBAtom)]
            r_atoms = sorted(r_atoms, key=lambda x: x.idx)
            if 4 < len(r_atoms) <= 6:
                res = list(set([whichrestype(a) for a in r_atoms]))
                # re-sort ring atoms for only ligands, because HETATM numbering is not canonical in OpenBabel
                if res[0] == 'UNL':
                    ligand_orig_idx = [self.Mapper.ligandmaps[self.bsid][a.idx] for a in r_atoms]
                    sort_order = np.argsort(np.array(ligand_orig_idx))
                    r_atoms = [r_atoms[i] for i in sort_order]
                if ring.IsAromatic() or res[0] in aromatic_amino or ring_is_planar(ring, r_atoms):
                    # Causes segfault with OpenBabel 2.3.2, so deactivated
                    # typ = ring.GetType() if not ring.GetType() == '' else 'unknown'
                    # Alternative typing
                    ring_type = '%s-membered' % len(r_atoms)
                    ring_atms = [r_atoms[a].coords for a in [0, 2, 4]]  # Probe atoms for normals, assuming planarity
                    ringv1 = vector(ring_atms[0], ring_atms[1])
                    ringv2 = vector(ring_atms[2], ring_atms[0])
                    atoms_orig_idx = [self.Mapper.mapid(r_atom.idx, mtype=self.mtype,
                                                        bsid=self.bsid) for r_atom in r_atoms]
                    orig_atoms = [self.Mapper.id_to_atom(idx) for idx in atoms_orig_idx]
                    rings.append(AromaticRing(atoms=r_atoms,
                                              orig_atoms=orig_atoms,
                                              atoms_orig_idx=atoms_orig_idx,
                                              normal=normalize_vector(np.cross(ringv1, ringv2)),
                                              obj=ring,
                                              center=centroid([ra.coords for ra in r_atoms]),
                                              type=ring_type))
        return rings

    def append_func_group_to_data(
        self,
        a: pybel.Atom | list[pybel.Atom],
        a_set: list[ProteinCharge | LigandCharge],
        a_orig_idx: int | list[int],
        charge_type: str,
        center: Coordinate,
        fgroup: str,
        res: OBResidue | None = None,
    ) -> list[ProteinCharge | LigandCharge]:
        """Append atoms that are part of a functional group to the corresponding charge record."""
        atoms = a if isinstance(a, list) else [a]
        atom_indices = a_orig_idx if isinstance(a_orig_idx, list) else [a_orig_idx]
        if res is None:
            original_atoms = [self.Mapper.id_to_atom(idx) for idx in atom_indices]
            a_set.append(LigandCharge(
                atoms=atoms,
                orig_atoms=original_atoms,
                atoms_orig_idx=atom_indices,
                type=charge_type,
                center=center,
                fgroup=fgroup,
            ))
        else:
            a_set.append(ProteinCharge(
                atoms=atoms,
                atoms_orig_idx=atom_indices,
                type=charge_type,
                center=center,
                restype=res.GetName(),
                resnr=res.GetNum(),
                reschain=res.GetChain(),
            ))
        return a_set

    def append_if_charged_func_group(
        self,
        a: pybel.Atom,
        a_set: list[ProteinCharge | LigandCharge],
        res: OBResidue | None = None,
    ) -> list[ProteinCharge | LigandCharge]:
        """Checks if atom is part of a charged functional group and appends it to a_set if True."""
        a_orig_idx = self.Mapper.mapid(a.idx, mtype=self.mtype, bsid=self.bsid)
        if self.is_functional_group(a, 'quartamine'):
            a_set = self.append_func_group_to_data(a=a, a_set=a_set, a_orig_idx=a_orig_idx,
                                                   charge_type='positive', center=list(a.coords), fgroup='quartamine',
                                                   res=res)
        elif self.is_functional_group(a, 'tertamine'):
            a_set = self.append_func_group_to_data(a=a, a_set=a_set, a_orig_idx=a_orig_idx,
                                                   charge_type='positive', center=list(a.coords), fgroup='tertamine',
                                                   res=res)
        if self.is_functional_group(a, 'sulfonium'):
            a_set = self.append_func_group_to_data(a=a, a_set=a_set, a_orig_idx=a_orig_idx,
                                                   charge_type='positive', center=list(a.coords), fgroup='sulfonium',
                                                   res=res)
        if self.is_functional_group(a, 'phosphate'):
            a_contributing = [a, ]
            a_contributing_orig_idx = [a_orig_idx, ]
            [a_contributing.append(pybel.Atom(neighbor)) for neighbor in pybel.ob.OBAtomAtomIter(a.OBAtom)]
            [a_contributing_orig_idx.append(self.Mapper.mapid(neighbor.idx, mtype=self.mtype, bsid=self.bsid))
             for neighbor in a_contributing]
            a_set = self.append_func_group_to_data(a=a_contributing, a_set=a_set,
                                                   a_orig_idx=a_contributing_orig_idx,
                                                   charge_type='negative', center=a.coords, fgroup='phosphate',
                                                   res=res)
        if self.is_functional_group(a, 'sulfonicacid'):
            a_contributing = [a, ]
            a_contributing_orig_idx = [a_orig_idx, ]
            [a_contributing.append(pybel.Atom(neighbor)) for neighbor in pybel.ob.OBAtomAtomIter(a.OBAtom) if
             neighbor.GetAtomicNum() == 8]
            [a_contributing_orig_idx.append(self.Mapper.mapid(neighbor.idx, mtype=self.mtype, bsid=self.bsid))
             for neighbor in a_contributing]
            a_set = self.append_func_group_to_data(a=a_contributing, a_set=a_set,
                                                   a_orig_idx=a_contributing_orig_idx,
                                                   charge_type='negative', center=a.coords, fgroup='sulfonicacid',
                                                   res=res)
        elif self.is_functional_group(a, 'sulfate'):
            a_contributing = [a, ]
            a_contributing_orig_idx = [a_orig_idx, ]
            [a_contributing_orig_idx.append(self.Mapper.mapid(neighbor.idx, mtype=self.mtype, bsid=self.bsid))
             for neighbor in a_contributing]
            [a_contributing.append(pybel.Atom(neighbor)) for neighbor in pybel.ob.OBAtomAtomIter(a.OBAtom)]
            a_set = self.append_func_group_to_data(a=a_contributing, a_set=a_set,
                                                   a_orig_idx=a_contributing_orig_idx,
                                                   charge_type='negative', center=a.coords, fgroup='sulfate',
                                                   res=res)
        if self.is_functional_group(a, 'carboxylate'):
            a_contributing = [pybel.Atom(neighbor) for neighbor in pybel.ob.OBAtomAtomIter(a.OBAtom)
                              if neighbor.GetAtomicNum() == 8]
            a_contributing_orig_idx = [self.Mapper.mapid(neighbor.idx, mtype=self.mtype, bsid=self.bsid)
                                       for neighbor in a_contributing]
            a_set = self.append_func_group_to_data(a=a_contributing, a_set=a_set,
                                                   a_orig_idx=a_contributing_orig_idx,
                                                   charge_type='negative',
                                                   center=centroid([a.coords for a in a_contributing]),
                                                   fgroup='carboxylate', res=res)
        elif self.is_functional_group(a, 'guanidine'):
            a_contributing = [pybel.Atom(neighbor) for neighbor in pybel.ob.OBAtomAtomIter(a.OBAtom)
                              if neighbor.GetAtomicNum() == 7]
            a_contributing_orig_idx = [self.Mapper.mapid(neighbor.idx, mtype=self.mtype, bsid=self.bsid)
                                       for neighbor in a_contributing]
            a_set = self.append_func_group_to_data(a=a_contributing, a_set=a_set,
                                                   a_orig_idx=a_contributing_orig_idx,
                                                   charge_type='positive', center=a.coords, fgroup='guanidine',
                                                   res=res)
        return a_set

    def get_hydrophobic_atoms(self) -> list[HydrophobicAtom]:
        return self.hydroph_atoms

    def get_hba(self) -> list[HydrogenBondAcceptor]:
        return self.hbond_acc_atoms

    def get_hbd(self) -> list[HydrogenBondDonor]:
        return [don_pair for don_pair in self.hbond_don_atom_pairs if don_pair.type == 'regular']

    def get_weak_hbd(self) -> list[HydrogenBondDonor]:
        return [don_pair for don_pair in self.hbond_don_atom_pairs if don_pair.type == 'weak']

    def get_pos_charged(self) -> list[ProteinCharge | LigandCharge]:
        return [charge for charge in self.charged if charge.type == 'positive']

    def get_neg_charged(self) -> list[ProteinCharge | LigandCharge]:
        return [charge for charge in self.charged if charge.type == 'negative']

    @staticmethod
    def is_functional_group(atom: pybel.Atom, group: str) -> bool:
        """Given a pybel atom, look up if it belongs to a function group"""
        n_atoms = [a_neighbor.GetAtomicNum() for a_neighbor in pybel.ob.OBAtomAtomIter(atom.OBAtom)]

        if group in ['quartamine', 'tertamine'] and atom.atomicnum == 7:  # Nitrogen
            # It's a nitrogen, so could be a protonated amine or quaternary ammonium
            if '1' not in n_atoms and len(n_atoms) == 4:
                return True if group == 'quartamine' else False  # It's a quat. ammonium (N with 4 residues != H)
            elif atom.OBAtom.GetHyb() == 3 and len(n_atoms) >= 3:
                return True if group == 'tertamine' else False  # It's sp3-hybridized, so could pick up an hydrogen
            else:
                return False

        if group in ['sulfonium', 'sulfonicacid', 'sulfate'] and atom.atomicnum == 16:  # Sulfur
            if '1' not in n_atoms and len(n_atoms) == 3:  # It's a sulfonium (S with 3 residues != H)
                return True if group == 'sulfonium' else False
            elif n_atoms.count(8) == 3:  # It's a sulfonate or sulfonic acid
                return True if group == 'sulfonicacid' else False
            elif n_atoms.count(8) == 4:  # It's a sulfate
                return True if group == 'sulfate' else False

        if group == 'phosphate' and atom.atomicnum == 15:  # Phosphor
            if set(n_atoms) == {8}:  # It's a phosphate
                return True

        if group in ['carboxylate', 'guanidine'] and atom.atomicnum == 6:  # It's a carbon atom
            if n_atoms.count(8) == 2 and n_atoms.count(6) == 1:
                # In esters and (hemi)acetals, at least one of the oxygens is bound to a second carbon
                o_carbons = [[o_neighbor.GetAtomicNum() for o_neighbor in pybel.ob.OBAtomAtomIter(neighbor)].count(6)
                             for neighbor in pybel.ob.OBAtomAtomIter(atom.OBAtom) if neighbor.GetAtomicNum() == 8]
                if max(o_carbons) == 1:  # It's a carboxylate group
                    return True if group == 'carboxylate' else False
            elif n_atoms.count(7) == 3 and len(n_atoms) == 3:  # It's a guanidine group
                nitro_partners = []
                for nitro in pybel.ob.OBAtomAtomIter(atom.OBAtom):
                    nitro_partners.append(len([b_neighbor for b_neighbor in pybel.ob.OBAtomAtomIter(nitro)]))
                if min(nitro_partners) == 1:  # One nitrogen is only connected to the carbon, can pick up a H
                    return True if group == 'guanidine' else False

        if group == 'halocarbon' and atom.atomicnum in [9, 17, 35, 53]:  # Halogen atoms
            n_atoms = [na for na in pybel.ob.OBAtomAtomIter(atom.OBAtom) if na.GetAtomicNum() == 6]
            if len(n_atoms) == 1:  # Halocarbon
                return True
        else:
            return False


class PLInteraction:
    """Class to store a ligand, a protein and their interactions."""

    def __init__(self, lig_obj: "Ligand", bs_obj: "BindingSite", protcomplex: "PDBComplex") -> None:
        """Detect all interactions when initializing"""
        self.ligand = lig_obj
        self.lig_members = lig_obj.members
        self.pdbid = protcomplex.pymol_name
        self.bindingsite = bs_obj
        self.Mapper = protcomplex.Mapper
        self.output_path = protcomplex.output_path
        self.altconf = protcomplex.altconf
        direct_cif = protcomplex.filetype == 'mcif'
        # #@todo Refactor code to combine different directionality

        self.saltbridge_lneg = saltbridge(self.bindingsite.get_pos_charged(), self.ligand.get_neg_charged(), True)
        self.saltbridge_pneg = saltbridge(self.ligand.get_pos_charged(), self.bindingsite.get_neg_charged(), False)

        self.all_hbonds_ldon = hbonds(self.bindingsite.get_hba(),
                                      self.ligand.get_hbd(), False, 'strong', direct_cif=direct_cif)
        self.all_hbonds_pdon = hbonds(self.ligand.get_hba(),
                                      self.bindingsite.get_hbd(), True, 'strong', direct_cif=direct_cif)

        self.hbonds_ldon = self.refine_hbonds_ldon(self.all_hbonds_ldon, self.saltbridge_lneg,
                                                   self.saltbridge_pneg)
        self.hbonds_pdon = self.refine_hbonds_pdon(self.all_hbonds_pdon, self.saltbridge_lneg,
                                                   self.saltbridge_pneg)

        self.pistacking = pistacking(self.bindingsite.rings, self.ligand.rings)

        self.all_pication_laro = pication(self.ligand.rings, self.bindingsite.get_pos_charged(), True)
        self.all_pication_paro = pication(self.bindingsite.rings, self.ligand.get_pos_charged(), False)

        self.pication_laro = self.refine_pication(self.all_pication_laro, self.pistacking)
        self.pication_paro = self.refine_pication(self.all_pication_paro, self.pistacking)

        self.all_hydrophobic_contacts = hydrophobic_interactions(self.bindingsite.get_hydrophobic_atoms(),
                                                                 self.ligand.get_hydrophobic_atoms())
        self.hydrophobic_contacts = self.refine_hydrophobic(self.all_hydrophobic_contacts, self.pistacking)
        self.halogen_bonds = halogen(self.bindingsite.halogenbond_acc, self.ligand.halogenbond_don,
                                direct_cif=direct_cif)
        self.water_bridges = water_bridges(self.bindingsite.get_hba(), self.ligand.get_hba(),
                                           self.bindingsite.get_hbd(), self.ligand.get_hbd(),
                                           self.ligand.water)

        self.water_bridges = self.refine_water_bridges(self.water_bridges, self.hbonds_ldon, self.hbonds_pdon)

        self.metal_complexes = metal_complexation(self.ligand.metals, self.ligand.metal_binding,
                                                  self.bindingsite.metal_binding)

        self.all_itypes = self.saltbridge_lneg + self.saltbridge_pneg + self.hbonds_pdon
        self.all_itypes = self.all_itypes + self.hbonds_ldon + self.pistacking + self.pication_laro + self.pication_paro
        self.all_itypes = self.all_itypes + self.hydrophobic_contacts + self.halogen_bonds + self.water_bridges
        self.all_itypes = self.all_itypes + self.metal_complexes

        self.no_interactions = all(len(i) == 0 for i in self.all_itypes)
        self.unpaired_hba, self.unpaired_hbd, self.unpaired_hal = self.find_unpaired_ligand()
        self.unpaired_hba_orig_idx = [self.Mapper.mapid(atom.idx, mtype='ligand', bsid=self.ligand.bsid)
                                      for atom in self.unpaired_hba]
        self.unpaired_hbd_orig_idx = [self.Mapper.mapid(atom.idx, mtype='ligand', bsid=self.ligand.bsid)
                                      for atom in self.unpaired_hbd]
        self.unpaired_hal_orig_idx = [self.Mapper.mapid(atom.idx, mtype='ligand', bsid=self.ligand.bsid)
                                      for atom in self.unpaired_hal]
        self.num_unpaired_hba, self.num_unpaired_hbd = len(self.unpaired_hba), len(self.unpaired_hbd)
        self.num_unpaired_hal = len(self.unpaired_hal)

        # Exclude empty chains (coming from ligand as a target, from metal complexes)
        self.interacting_chains = sorted(list(set([i.reschain for i in self.all_itypes
                                                   if i.reschain not in [' ', None]])))

        # Get all interacting residues, excluding ligand and water molecules
        self.interacting_res = list(set([''.join([str(i.resnr), str(i.reschain)]) for i in self.all_itypes
                                         if i.restype not in ['LIG', 'HOH']]))
        if len(self.interacting_res) != 0:
            logger.info(
                f'ligand interacts with {len(self.interacting_res)} binding site residue(s) in chain(s) {self.interacting_chains}')
            interactions_list = []
            num_saltbridges = len(self.saltbridge_lneg + self.saltbridge_pneg)
            num_hbonds = len(self.hbonds_ldon + self.hbonds_pdon)
            num_pication = len(self.pication_laro + self.pication_paro)
            num_pistack = len(self.pistacking)
            num_halogen = len(self.halogen_bonds)
            num_waterbridges = len(self.water_bridges)
            if num_saltbridges != 0:
                interactions_list.append('%i salt bridge(s)' % num_saltbridges)
            if num_hbonds != 0:
                interactions_list.append('%i hydrogen bond(s)' % num_hbonds)
            if num_pication != 0:
                interactions_list.append('%i pi-cation interaction(s)' % num_pication)
            if num_pistack != 0:
                interactions_list.append('%i pi-stacking(s)' % num_pistack)
            if num_halogen != 0:
                interactions_list.append('%i halogen bond(s)' % num_halogen)
            if num_waterbridges != 0:
                interactions_list.append('%i water bridge(s)' % num_waterbridges)
            if not len(interactions_list) == 0:
                logger.info(f'complex uses {interactions_list}')
        else:
            logger.info('no interactions for this ligand')

    def find_unpaired_ligand(
        self,
    ) -> tuple[list[pybel.Atom], list[pybel.Atom], list[pybel.Atom]]:
        """Identify unpaired functional in groups in ligands, involving H-Bond donors, acceptors, halogen bond donors.
        """
        unpaired_hba, unpaired_hbd, unpaired_hal = [], [], []
        # Unpaired hydrogen bond acceptors/donors in ligand (not used for hydrogen bonds/water, salt bridges/mcomplex)
        involved_atoms = [hbond.a.idx for hbond in self.hbonds_pdon] + [hbond.d.idx for hbond in self.hbonds_ldon]
        [[involved_atoms.append(atom.idx) for atom in sb.negative.atoms] for sb in self.saltbridge_lneg]
        [[involved_atoms.append(atom.idx) for atom in sb.positive.atoms] for sb in self.saltbridge_pneg]
        [involved_atoms.append(wb.a.idx) for wb in self.water_bridges if wb.protisdon]
        [involved_atoms.append(wb.d.idx) for wb in self.water_bridges if not wb.protisdon]
        [involved_atoms.append(mcomplex.target.atom.idx) for mcomplex in self.metal_complexes
         if mcomplex.location == 'ligand']
        for atom in [hba.a for hba in self.ligand.get_hba()]:
            if atom.idx not in involved_atoms:
                unpaired_hba.append(atom)
        for atom in [hbd.d for hbd in self.ligand.get_hbd()]:
            if atom.idx not in involved_atoms:
                unpaired_hbd.append(atom)

        # unpaired halogen bond donors in ligand (not used for the previous + halogen bonds)
        [involved_atoms.append(atom.don.x.idx) for atom in self.halogen_bonds]
        for atom in [haldon.x for haldon in self.ligand.halogenbond_don]:
            if atom.idx not in involved_atoms:
                unpaired_hal.append(atom)

        return unpaired_hba, unpaired_hbd, unpaired_hal

    @staticmethod
    def refine_hydrophobic(
        all_h: list[HydrophobicInteraction],
        pistacks: list[PiStack],
    ) -> list[HydrophobicInteraction]:
        """Apply several rules to reduce the number of hydrophobic interactions."""
        sel = {}
        #  1. Rings interacting via stacking can't have additional hydrophobic contacts between each other.
        for pistack, h in itertools.product(pistacks, all_h):
            h1, h2 = h.bsatom.idx, h.ligatom.idx
            brs, lrs = [p1.idx for p1 in pistack.proteinring.atoms], [p2.idx for p2 in pistack.ligandring.atoms]
            if h1 in brs and h2 in lrs:
                sel[(h1, h2)] = "EXCLUDE"
        hydroph = [h for h in all_h if not (h.bsatom.idx, h.ligatom.idx) in sel]
        sel2 = {}
        #  2. If a ligand atom interacts with several binding site atoms in the same residue,
        #  keep only the one with the closest distance
        for h in hydroph:
            key = (h.ligatom.idx, h.reschain, h.resnr)
            if key not in sel2 or sel2[key].distance > h.distance:
                sel2[key] = h
        hydroph = [h for h in sel2.values()]
        hydroph_final = []
        #  3. If a protein atom interacts with several neighboring ligand atoms, just keep the one with the closest dist
        if config.PEPTIDES or config.INTRA or config.CHAINS or config.REGIONS:
            # the ligand also consists of amino acid residues, repeat step 2 just the other way around
            sel3 = {}
            for h in hydroph:
                key = (h.bsatom.idx, h.reschain_l, h.resnr_l)
                if key not in sel3 or sel3[key].distance > h.distance:
                    sel3[key] = h
            hydroph_final = [h for h in sel3.values()]
        else:
            # for other ligands find hydrophobic patches for which only the shortest interactions is reported
            bsclust = {}
            for h in hydroph:
                if h.bsatom.idx not in bsclust:
                    bsclust[h.bsatom.idx] = [h, ]
                else:
                    bsclust[h.bsatom.idx].append(h)

            idx_to_h = {}
            for bs in [a for a in bsclust if len(bsclust[a]) == 1]:
                hydroph_final.append(bsclust[bs][0])

            # A list of tuples with the idx of an atom and one of its neighbours is created
            for bs in [a for a in bsclust if not len(bsclust[a]) == 1]:
                tuples = []
                all_idx = [i.ligatom.idx for i in bsclust[bs]]
                for b in bsclust[bs]:
                    idx = b.ligatom.idx
                    neigh = [na for na in pybel.ob.OBAtomAtomIter(b.ligatom.OBAtom)]
                    for n in neigh:
                        n_idx = n.GetIdx()
                        if n_idx in all_idx:
                            if n_idx < idx:
                                tuples.append((n_idx, idx))
                            else:
                                tuples.append((idx, n_idx))
                            idx_to_h[idx] = b

                tuples = list(set(tuples))
                tuples = sorted(tuples, key=itemgetter(1))
                clusters = cluster_doubles(tuples)  # Cluster connected atoms (i.e. find hydrophobic patches)

                for cluster in clusters:
                    min_dist = float('inf')
                    min_h = None
                    for atm_idx in cluster:
                        h = idx_to_h[atm_idx]
                        if h.distance < min_dist:
                            min_dist = h.distance
                            min_h = h
                    hydroph_final.append(min_h)
        before, reduced = len(all_h), len(hydroph_final)
        if not before == 0 and not before == reduced:
            logger.info(f'reduced number of hydrophobic contacts from {before} to {reduced}')
        return hydroph_final

    @staticmethod
    def refine_hbonds_ldon(
        all_hbonds: list[HydrogenBond],
        salt_lneg: list[SaltBridge],
        salt_pneg: list[SaltBridge],
    ) -> list[HydrogenBond]:
        """Refine selection of hydrogen bonds. Do not allow groups which already form salt bridges to form H-Bonds."""
        i_set = {}
        for hbond in all_hbonds:
            i_set[hbond] = False
            for salt in salt_pneg:
                protidx, ligidx = [at.idx for at in salt.negative.atoms], [at.idx for at in salt.positive.atoms]
                if hbond.d.idx in ligidx and hbond.a.idx in protidx:
                    i_set[hbond] = True
            for salt in salt_lneg:
                protidx, ligidx = [at.idx for at in salt.positive.atoms], [at.idx for at in salt.negative.atoms]
                if hbond.d.idx in ligidx and hbond.a.idx in protidx:
                    i_set[hbond] = True

        # Allow only one hydrogen bond per donor, select interaction with larger donor angle
        second_set = {}
        hbls = [k for k in i_set.keys() if not i_set[k]]
        for hbl in hbls:
            if hbl.d.idx not in second_set:
                second_set[hbl.d.idx] = (hbl.angle, hbl)
            else:
                if second_set[hbl.d.idx][0] < hbl.angle:
                    second_set[hbl.d.idx] = (hbl.angle, hbl)
        return [hb[1] for hb in second_set.values()]

    @staticmethod
    def refine_hbonds_pdon(
        all_hbonds: list[HydrogenBond],
        salt_lneg: list[SaltBridge],
        salt_pneg: list[SaltBridge],
    ) -> list[HydrogenBond]:
        """Refine selection of hydrogen bonds. Do not allow groups which already form salt bridges to form H-Bonds with
        atoms of the same group.
        """
        i_set = {}
        for hbond in all_hbonds:
            i_set[hbond] = False
            for salt in salt_lneg:
                protidx, ligidx = [at.idx for at in salt.positive.atoms], [at.idx for at in salt.negative.atoms]
                if hbond.a.idx in ligidx and hbond.d.idx in protidx:
                    i_set[hbond] = True
            for salt in salt_pneg:
                protidx, ligidx = [at.idx for at in salt.negative.atoms], [at.idx for at in salt.positive.atoms]
                if hbond.a.idx in ligidx and hbond.d.idx in protidx:
                    i_set[hbond] = True

        # Allow only one hydrogen bond per donor, select interaction with larger donor angle
        second_set = {}
        hbps = [k for k in i_set.keys() if not i_set[k]]
        for hbp in hbps:
            if hbp.d.idx not in second_set:
                second_set[hbp.d.idx] = (hbp.angle, hbp)
            else:
                if second_set[hbp.d.idx][0] < hbp.angle:
                    second_set[hbp.d.idx] = (hbp.angle, hbp)
        return [hb[1] for hb in second_set.values()]

    @staticmethod
    def refine_pication(
        all_picat: list[PiCationInteraction],
        stacks: list[PiStack],
    ) -> list[PiCationInteraction]:
        """Just important for constellations with histidine involved. If the histidine ring is positioned in stacking
        position to an aromatic ring in the ligand, there is in most cases stacking and pi-cation interaction reported
        as histidine also carries a positive charge in the ring. For such cases, only report stacking.
        """
        i_set = []
        for picat in all_picat:
            exclude = False
            if picat.restype == 'HIS':
                for stack in stacks:
                    if whichresnumber(stack.proteinring.atoms[0]) == picat.resnr and picat.ring.obj == stack.ligandring.obj:
                        exclude = True
            # HIS could also be on ligand side for protein-protein interactions
            if picat.restype_l == 'HIS':
                for stack in stacks:
                    if whichresnumber(stack.ligandring.atoms[0]) == picat.resnr_l and picat.ring.obj == stack.proteinring.obj:
                        exclude = True
            if not exclude:
                i_set.append(picat)
        return i_set

    @staticmethod
    def refine_water_bridges(
        wbridges: list[WaterBridge],
        hbonds_ldon: list[HydrogenBond],
        hbonds_pdon: list[HydrogenBond],
    ) -> list[WaterBridge]:
        """A donor atom already forming a hydrogen bond is not allowed to form a water bridge. Each water molecule
        can only be donor for two water bridges, selecting the constellation with the omega angle closest to 110 deg."""
        donor_atoms_hbonds = [hb.d_orig_idx for hb in hbonds_ldon + hbonds_pdon]
        candidates = {}
        omega = 110.0

        # A donor atom already forming a hydrogen bond does not form a water bridge
        for position, wbridge in enumerate(wbridges):
            if wbridge.d_orig_idx not in donor_atoms_hbonds:
                candidates.setdefault(wbridge.water_orig_idx, []).append((position, wbridge))

        # Just two hydrogen bonds per water molecule, each acceptor only once, and the atom on
        # the binding site side only once as long as the water has another partner left. The
        # constellations with the angle at the water closest to omega are taken first. Without
        # the second rule, a water bridging two residues reports the one with the better angles
        # twice and the other one is lost.
        selected = []
        for water_candidates in candidates.values():
            water_candidates = sorted(water_candidates, key=lambda x: abs(omega - x[1].w_angle))
            used_acceptors, used_partners, chosen = set(), set(), []
            for skip_used_partner in (True, False):
                for position, wbridge in water_candidates:
                    if len(chosen) == 2:
                        break
                    partner = wbridge.d_orig_idx if wbridge.protisdon else wbridge.a_orig_idx
                    if wbridge.a_orig_idx in used_acceptors:
                        continue
                    if partner in used_partners and skip_used_partner:
                        continue
                    used_acceptors.add(wbridge.a_orig_idx)
                    used_partners.add(partner)
                    chosen.append((position, wbridge))
            selected += chosen

        return [wbridge for position, wbridge in sorted(selected, key=itemgetter(0))]


class BindingSite(Mol):
    def __init__(
        self,
        atoms: list[pybel.Atom],
        protcomplex: pybel.Molecule,
        cclass: "PDBComplex",
        altconf: list[int],
        min_dist: dict[str, tuple[float, str]],
        mapper: "Mapper",
        regions: RegionPair | None,
    ) -> None:
        """Find all relevant parts which could take part in interactions"""
        Mol.__init__(self, altconf, mapper, mtype='protein', bsid=None)
        self.complex = cclass
        self.full_mol = protcomplex
        self.all_atoms = atoms
        self.min_dist = min_dist  # Minimum distance of bs res to ligand
        self.regions = regions
        self.bs_res = list(set([''.join([str(whichresnumber(a)), whichchain(a)]) for a in self.all_atoms]))  # e.g. 47A
        self.rings = self.find_rings(self.full_mol, self.all_atoms)
        self.hydroph_atoms = self.hydrophobic_atoms(self.all_atoms)
        self.hbond_acc_atoms = self.find_hba(self.all_atoms)
        self.hbond_don_atom_pairs = self.find_hbd(self.all_atoms, self.hydroph_atoms)
        self.charged = self.find_charged(self.full_mol)
        self.halogenbond_acc = self.find_hal(self.all_atoms)
        self.metal_binding = self.find_metal_binding(self.full_mol)

    def find_hal(self, atoms: list[pybel.Atom]) -> list[HalogenBondAcceptor]:
        """Look for halogen bond acceptors (Y-{O|P|N|S}, with Y=C,P,S)"""
        a_set = []
        # All oxygens, nitrogen, sulfurs with neighboring carbon, phosphor, nitrogen or sulfur
        for a in [at for at in atoms if at.atomicnum in [8, 7, 16]]:
            n_atoms = [na for na in pybel.ob.OBAtomAtomIter(a.OBAtom) if na.GetAtomicNum() in [6, 7, 15, 16]]
            if len(n_atoms) == 1:  # Proximal atom
                o_orig_idx = self.Mapper.mapid(a.idx, mtype=self.mtype, bsid=self.bsid)
                y_orig_idx = self.Mapper.mapid(n_atoms[0].GetIdx(), mtype=self.mtype, bsid=self.bsid)
                a_set.append(HalogenBondAcceptor(
                    o=a, o_orig_idx=o_orig_idx, y=pybel.Atom(n_atoms[0]), y_orig_idx=y_orig_idx))
        return a_set

    def find_charged(self, mol: pybel.Molecule) -> list[ProteinCharge]:
        """Looks for positive charges in arginine, histidine or lysine, for negative in aspartic and glutamic acid."""
        """If nucleic acids are part of the receptor, looks for negative charges in phosphate backbone"""
        a_set = []
        # Iterate through all residue, exclude those in chains defined as peptides
        for res in [r for r in pybel.ob.OBResidueIter(mol.OBMol) if residue_belongs_to_receptor(r, self.regions)]:
            if config.INTRA is not None:
                if res.GetChain() != config.INTRA:
                    continue
            a_contributing = []
            a_contributing_orig_idx = []
            if res.GetName() in ('ARG', 'HIS', 'LYS'):  # Arginine, Histidine or Lysine have charged sidechains
                for a in pybel.ob.OBResidueAtomIter(res):
                    if a.GetType().startswith('N') and _is_charge_sidechain_atom(res, a, self.complex.filetype == 'mcif') \
                            and not self.Mapper.mapid(a.GetIdx(), mtype='protein') in self.altconf:
                        a_contributing.append(pybel.Atom(a))
                        a_contributing_orig_idx.append(self.Mapper.mapid(a.GetIdx(), mtype='protein'))
                if not len(a_contributing) == 0:
                    a_set.append(ProteinCharge(atoms=a_contributing,
                                               atoms_orig_idx=a_contributing_orig_idx,
                                               type='positive',
                                               center=centroid([ac.coords for ac in a_contributing]),
                                               restype=res.GetName(),
                                               resnr=res.GetNum(),
                                               reschain=res.GetChain()))
            elif res.GetName() in ('GLU', 'ASP'):  # Aspartic or Glutamic Acid
                for a in pybel.ob.OBResidueAtomIter(res):
                    if a.GetType().startswith('O') and _is_charge_sidechain_atom(res, a, self.complex.filetype == 'mcif') \
                            and not self.Mapper.mapid(a.GetIdx(), mtype='protein') in self.altconf:
                        a_contributing.append(pybel.Atom(a))
                        a_contributing_orig_idx.append(self.Mapper.mapid(a.GetIdx(), mtype='protein'))
                if not len(a_contributing) == 0:
                    a_set.append(ProteinCharge(atoms=a_contributing,
                                               atoms_orig_idx=a_contributing_orig_idx,
                                               type='negative',
                                               center=centroid([ac.coords for ac in a_contributing]),
                                               restype=res.GetName(),
                                               resnr=res.GetNum(),
                                               reschain=res.GetChain()))
            if res.GetName() in config.DNA + config.RNA and config.DNARECEPTOR: # nucleic acids have negative charge in sugar phosphate
                for a in pybel.ob.OBResidueAtomIter(res):
                    if a.GetType().startswith('P') \
                            and _is_nucleic_phosphate_atom(res, a, self.complex.filetype == 'mcif') \
                            and not self.Mapper.mapid(a.GetIdx(), mtype='protein') in self.altconf:
                        a_contributing.append(pybel.Atom(a))
                        a_contributing_orig_idx.append(self.Mapper.mapid(a.GetIdx(), mtype='protein'))
                if not len(a_contributing) == 0:
                    a_set.append(ProteinCharge(
                        atoms=a_contributing,
                        atoms_orig_idx=a_contributing_orig_idx,
                        type='negative',
                        center=centroid([ac.coords for ac in a_contributing]),
                        restype=res.GetName(),
                        resnr=res.GetNum(),
                        reschain=res.GetChain(),
                    ))
            if config.KEEPMOD and res.GetName() in self.complex.modres:
                atom_indices = [a.GetIdx() for a in pybel.ob.OBResidueAtomIter(res)]
                atoms = [atm for atm in self.all_atoms if atm.idx in atom_indices]
                for a in atoms:
                    a_set = self.append_if_charged_func_group(a=a, a_set=a_set, res=res)
        return a_set

    def find_metal_binding(self, mol: pybel.Molecule) -> list[ProteinMetalBinding]:
        """Looks for atoms that could possibly be involved in chelating a metal ion.
        This can be any main chain oxygen atom or oxygen, nitrogen and sulfur from specific amino acids"""
        a_set = []
        for res in pybel.ob.OBResidueIter(mol.OBMol):
            if (
                self.complex.filetype == "mcif"
                and config.CHAINS is not None
                and not residue_belongs_to_receptor(res, self.regions)
            ):
                continue
            restype, reschain, resnr = res.GetName().upper(), res.GetChain(), res.GetNum()
            if restype in ['ASP', 'GLU', 'SER', 'THR', 'TYR']:  # Look for oxygens here
                for a in pybel.ob.OBResidueAtomIter(res):
                    if a.GetType().startswith('O') and _is_metal_sidechain_atom(res, a, self.complex.filetype == 'mcif') \
                            and not self.Mapper.mapid(a.GetIdx(), mtype='protein') in self.altconf:
                        atom_orig_idx = self.Mapper.mapid(a.GetIdx(), mtype=self.mtype, bsid=self.bsid)
                        a_set.append(ProteinMetalBinding(
                            atom=pybel.Atom(a), atom_orig_idx=atom_orig_idx, type='O',
                            restype=restype, resnr=resnr, reschain=reschain,
                            location='protein.sidechain'))
            if restype == 'HIS':  # Look for nitrogen here
                for a in pybel.ob.OBResidueAtomIter(res):
                    if a.GetType().startswith('N') and _is_metal_sidechain_atom(res, a, self.complex.filetype == 'mcif') \
                            and not self.Mapper.mapid(a.GetIdx(), mtype='protein') in self.altconf:
                        atom_orig_idx = self.Mapper.mapid(a.GetIdx(), mtype=self.mtype, bsid=self.bsid)
                        a_set.append(ProteinMetalBinding(
                            atom=pybel.Atom(a), atom_orig_idx=atom_orig_idx, type='N',
                            restype=restype, resnr=resnr, reschain=reschain,
                            location='protein.sidechain'))
            if restype == 'CYS':  # Look for sulfur here
                for a in pybel.ob.OBResidueAtomIter(res):
                    if a.GetType().startswith('S') and _is_metal_sidechain_atom(res, a, self.complex.filetype == 'mcif') \
                            and not self.Mapper.mapid(a.GetIdx(), mtype='protein') in self.altconf:
                        atom_orig_idx = self.Mapper.mapid(a.GetIdx(), mtype=self.mtype, bsid=self.bsid)
                        a_set.append(ProteinMetalBinding(
                            atom=pybel.Atom(a), atom_orig_idx=atom_orig_idx, type='S',
                            restype=restype, resnr=resnr, reschain=reschain,
                            location='protein.sidechain'))
            for a in pybel.ob.OBResidueAtomIter(res):  # All main chain oxygens
                if a.GetType().startswith('O') and _is_metal_mainchain_atom(res, a, self.complex.filetype == 'mcif') \
                        and not self.Mapper.mapid(a.GetIdx(), mtype='protein') in self.altconf and restype != 'HOH':
                    atom_orig_idx = self.Mapper.mapid(a.GetIdx(), mtype=self.mtype, bsid=self.bsid)
                    a_set.append(ProteinMetalBinding(
                        atom=pybel.Atom(a), atom_orig_idx=atom_orig_idx, type='O',
                        restype=res.GetName(), resnr=res.GetNum(), reschain=res.GetChain(),
                        location='protein.mainchain'))
        return a_set


class Ligand(Mol):
    def __init__(self, cclass: "PDBComplex", ligand: LigandRecord) -> None:
        altconf = cclass.altconf
        self.hetid, self.chain, self.position = ligand.hetid, ligand.chain, ligand.position
        self.bsid = (ligand.mol.title if ligand.regions is not None
                     else ':'.join([self.hetid, self.chain, str(self.position)]))
        Mol.__init__(self, altconf, cclass.Mapper, mtype='ligand', bsid=self.bsid)
        self.members = ligand.members
        self.longname = ligand.longname
        self.type = ligand.type
        self.complex = cclass
        self.molecule = ligand.mol  # Pybel Molecule
        # get canonical SMILES String, but not for peptide ligand (tend to be too long -> openBabel crashes)
        self.smiles = "" if (config.INTRA or config.PEPTIDES or config.CHAINS or config.REGIONS) else self.molecule.write(format='can')
        self.inchikey = self.molecule.write(format='inchikey')
        self.can_to_pdb = ligand.can_to_pdb
        if not len(self.smiles) == 0:
            self.smiles = self.smiles.split()[0]
        elif not (config.INTRA or config.PEPTIDES or config.CHAINS or config.REGIONS):
            logger.warning(f'could not write SMILES for ligand {ligand}')
            self.smiles = ''
        self.heavy_atoms = self.molecule.OBMol.NumHvyAtoms()  # Heavy atoms count
        self.all_atoms = self.molecule.atoms
        self.atmdict = {l.idx: l for l in self.all_atoms}
        self.rings = self.find_rings(self.molecule, self.all_atoms)
        self.hydroph_atoms = self.hydrophobic_atoms(self.all_atoms)
        self.hbond_acc_atoms = self.find_hba(self.all_atoms)
        self.num_rings = len(self.rings)
        if self.num_rings != 0:
            logger.info(f'contains {self.num_rings} aromatic ring(s)')
        descvalues = self.molecule.calcdesc()
        self.molweight, self.logp = float(descvalues['MW']), float(descvalues['logP'])
        self.num_rot_bonds = int(self.molecule.OBMol.NumRotors())
        self.atomorder = ligand.atomorder
        self.regions = ligand.regions

        ##########################################################
        # Special Case for hydrogen bond acceptor identification #
        ##########################################################

        self.inverse_mapping = {v: k for k, v in self.Mapper.ligandmaps[self.bsid].items()}
        self.pdb_to_idx_mapping = {v: k for k, v in self.Mapper.proteinmap.items()}
        self.hbond_don_atom_pairs = self.find_hbd(self.all_atoms, self.hydroph_atoms)

        ######
        donor_pairs = []
        for donor in self.all_atoms:
            pdbidx = self.Mapper.mapid(donor.idx, mtype='ligand', bsid=self.bsid, to='original')
            d = cclass.atoms[self.pdb_to_idx_mapping[pdbidx]]
            if d.OBAtom.IsHbondDonor():
                for adj_atom in [a for a in pybel.ob.OBAtomAtomIter(d.OBAtom) if a.IsHbondDonorH()]:
                    d_orig_atom = self.Mapper.id_to_atom(pdbidx)
                    donor_pairs.append(HydrogenBondDonor(
                        d=donor, d_orig_atom=d_orig_atom, d_orig_idx=pdbidx,
                        h=pybel.Atom(adj_atom), type='regular'))
        self.hbond_don_atom_pairs = donor_pairs
        #######

        self.charged = self.find_charged(self.all_atoms)
        self.centroid = centroid([a.coords for a in self.all_atoms])
        self.max_dist_to_center = max((euclidean3d(self.centroid, a.coords) for a in self.all_atoms))
        self.water = []
        for hoh in ligand.water:
            oxygens = [
                pybel.Atom(at)
                for at in pybel.ob.OBResidueAtomIter(hoh)
                if at.GetAtomicNum() == 8 and at.GetIdx() not in self.altconf
            ]

            if cclass.filetype != 'mcif':
                # Preserve the existing PDB behavior: use the last oxygen.
                oxygens = oxygens[-1:]

            for oxy in oxygens:
                if euclidean3d(self.centroid, oxy.coords) < self.max_dist_to_center + config.BS_DIST:
                    oxy_orig_idx = self.Mapper.mapid(oxy.idx, mtype='protein')
                    self.water.append(WaterMolecule(oxy=oxy, oxy_orig_idx=oxy_orig_idx))
        self.halogenbond_don = self.find_hal(self.all_atoms)
        self.metal_binding = self.find_metal_binding(self.all_atoms, self.water)
        self.metals = []
        for a in [a for a in self.all_atoms if a.type.upper() in config.METAL_IONS]:
            m_orig_idx = self.Mapper.mapid(a.idx, mtype=self.mtype, bsid=self.bsid)
            orig_m = self.Mapper.id_to_atom(m_orig_idx)
            self.metals.append(MetalAtom(m=a, m_orig_idx=m_orig_idx, orig_m=orig_m))
        self.num_hba, self.num_hbd = len(self.hbond_acc_atoms), len(self.hbond_don_atom_pairs)
        self.num_hal = len(self.halogenbond_don)

    def get_canonical_num(self, atomnum: int) -> int:
        """Converts internal atom ID into canonical atom ID. Agrees with Canonical SMILES in XML."""
        return self.atomorder[atomnum - 1]

    def find_hal(self, atoms: list[pybel.Atom]) -> list[HalogenBondDonor]:
        """Look for halogen bond donors (X-C, with X=F, Cl, Br, I)"""
        a_set = []
        for a in atoms:
            if self.is_functional_group(a, 'halocarbon'):
                n_atoms = [na for na in pybel.ob.OBAtomAtomIter(a.OBAtom) if na.GetAtomicNum() == 6]
                x_orig_idx = self.Mapper.mapid(a.idx, mtype=self.mtype, bsid=self.bsid)
                orig_x = self.Mapper.id_to_atom(x_orig_idx)
                c_orig_idx = [self.Mapper.mapid(na.GetIdx(), mtype=self.mtype, bsid=self.bsid) for na in n_atoms]
                a_set.append(HalogenBondDonor(
                    x=a, orig_x=orig_x, x_orig_idx=x_orig_idx,
                    c=pybel.Atom(n_atoms[0]), c_orig_idx=c_orig_idx))
        if len(a_set) != 0:
            logger.info(f'ligand contains {len(a_set)} halogen atom(s)')
        return a_set

    def find_charged(self, all_atoms: list[pybel.Atom]) -> list[LigandCharge]:
        """Identify all positively charged groups in a ligand. This search is not exhaustive, as the cases can be quite
        diverse. The typical cases seem to be protonated amines, quaternary ammoinium and sulfonium
        as mentioned in 'Cation-pi interactions in ligand recognition and catalysis' (Zacharias et al., 2002)).
        Identify negatively charged groups in the ligand.
        """
        a_set = []
        if not (config.INTRA or config.PEPTIDES or config.CHAINS or config.REGIONS):
            for a in all_atoms:
                a_set = self.append_if_charged_func_group(a=a, a_set=a_set)
        else:
            """We have peptide/protein chain as ligand"""
            """Looks for positive charges in arginine, histidine or lysine, for negative in aspartic and glutamic acid."""
            for res in pybel.ob.OBResidueIter(self.molecule.OBMol):
                if config.INTRA is not None:
                    if res.GetChain() != config.INTRA:
                        continue
                a_contributing = []
                a_contributing_orig_idx = []
                if res.GetName() in ('ARG', 'HIS', 'LYS'):  # Arginine, Histidine or Lysine have charged sidechains
                    for a in pybel.ob.OBResidueAtomIter(res):
                        if a.GetType().startswith('N') and _is_charge_sidechain_atom(res, a, self.complex.filetype == 'mcif') \
                                and not self.Mapper.mapid(a.GetIdx(), mtype=self.mtype, bsid=self.bsid) in self.altconf:
                            a_contributing.append(pybel.Atom(a))
                            a_contributing_orig_idx.append(self.Mapper.mapid(a.GetIdx(), mtype=self.mtype, bsid=self.bsid))
                    if not len(a_contributing) == 0:
                        a_set.append(LigandCharge(
                            atoms=a_contributing,
                            orig_atoms=[self.Mapper.id_to_atom(idx) for idx in a_contributing_orig_idx],
                            atoms_orig_idx=a_contributing_orig_idx,
                            type='positive',
                            center=centroid([ac.coords for ac in a_contributing]),
                            fgroup=res.GetName()+str(res.GetNum())+res.GetChain(),
                        ))
                elif res.GetName() in ('GLU', 'ASP'):  # Aspartic or Glutamic Acid
                    for a in pybel.ob.OBResidueAtomIter(res):
                        if a.GetType().startswith('O') and _is_charge_sidechain_atom(res, a, self.complex.filetype == 'mcif') \
                                and not self.Mapper.mapid(a.GetIdx(), mtype=self.mtype, bsid=self.bsid) in self.altconf:
                            a_contributing.append(pybel.Atom(a))
                            a_contributing_orig_idx.append(self.Mapper.mapid(a.GetIdx(), mtype=self.mtype, bsid=self.bsid))
                    if not len(a_contributing) == 0:
                        a_set.append(LigandCharge(
                            atoms=a_contributing,
                            orig_atoms=[self.Mapper.id_to_atom(idx) for idx in a_contributing_orig_idx],
                            atoms_orig_idx=a_contributing_orig_idx,
                            type='negative',
                            center=centroid([ac.coords for ac in a_contributing]),
                            fgroup=res.GetName()+str(res.GetNum())+res.GetChain(),
                        ))
                if config.KEEPMOD and res.GetName() in self.complex.modres:
                    atom_indices = [a.GetIdx() for a in pybel.ob.OBResidueAtomIter(res)]
                    atoms = [atm for atm in all_atoms if atm.idx in atom_indices]
                    for a in atoms:
                        a_set = self.append_if_charged_func_group(a=a, a_set=a_set)
        return a_set

    def find_metal_binding(
        self,
        lig_atoms: list[pybel.Atom],
        water_oxygens: list[WaterMolecule],
    ) -> list[LigandMetalBinding]:
        """Looks for atoms that could possibly be involved in binding a metal ion.
        This can be any water oxygen, as well as oxygen from carboxylate, phophoryl, phenolate, alcohol;
        nitrogen from imidazole; sulfur from thiolate.
        """
        a_set = []
        data = LigandMetalBinding
        for oxygen in water_oxygens:
            a_set.append(data(atom=oxygen.oxy, atom_orig_idx=oxygen.oxy_orig_idx, type='O', fgroup='water',
                              restype=whichrestype(oxygen.oxy), resnr=whichresnumber(oxygen.oxy),
                              reschain=whichchain(oxygen.oxy), location='water',
                              orig_atom=self.Mapper.id_to_atom(oxygen.oxy_orig_idx)))
        # #@todo Refactor code
        for a in lig_atoms:
            a_orig_idx = self.Mapper.mapid(a.idx, mtype='ligand', bsid=self.bsid)
            n_atoms = pybel.ob.OBAtomAtomIter(a.OBAtom)  # Neighboring atoms
            # All atomic numbers of neighboring atoms
            n_atoms_atomicnum = [n.GetAtomicNum() for n in pybel.ob.OBAtomAtomIter(a.OBAtom)]
            if a.atomicnum == 8:  # Oxygen
                if n_atoms_atomicnum.count('1') == 1 and len(n_atoms_atomicnum) == 2:  # Oxygen in alcohol (R-[O]-H)
                    a_set.append(data(atom=a, atom_orig_idx=a_orig_idx, type='O', fgroup='alcohol',
                                      restype=self.hetid, resnr=self.position, reschain=self.chain,
                                      location='ligand', orig_atom=self.Mapper.id_to_atom(a_orig_idx)))
                if True in [n.IsAromatic() for n in n_atoms] and not a.OBAtom.IsAromatic():  # Phenolate oxygen
                    a_set.append(data(atom=a, atom_orig_idx=a_orig_idx, type='O', fgroup='phenolate',
                                      restype=self.hetid, resnr=self.position, reschain=self.chain,
                                      location='ligand', orig_atom=self.Mapper.id_to_atom(a_orig_idx)))
            if a.atomicnum == 6:  # It's a carbon atom
                if n_atoms_atomicnum.count(8) == 2 and n_atoms_atomicnum.count(6) == 1:  # It's a carboxylate group
                    for neighbor in [n for n in n_atoms if n.GetAtomicNum() == 8]:
                        neighbor_orig_idx = self.Mapper.mapid(neighbor.GetIdx(), mtype='ligand', bsid=self.bsid)
                        a_set.append(data(atom=pybel.Atom(neighbor), atom_orig_idx=neighbor_orig_idx, type='O',
                                          fgroup='carboxylate',
                                          restype=self.hetid,
                                          resnr=self.position, reschain=self.chain,
                                          location='ligand', orig_atom=self.Mapper.id_to_atom(a_orig_idx)))
            if a.atomicnum == 15:  # It's a phosphor atom
                if n_atoms_atomicnum.count(8) >= 3:  # It's a phosphoryl
                    for neighbor in [n for n in n_atoms if n.GetAtomicNum() == 8]:
                        neighbor_orig_idx = self.Mapper.mapid(neighbor.GetIdx(), mtype='ligand', bsid=self.bsid)
                        a_set.append(data(atom=pybel.Atom(neighbor), atom_orig_idx=neighbor_orig_idx, type='O',
                                          fgroup='phosphoryl',
                                          restype=self.hetid,
                                          resnr=self.position, reschain=self.chain,
                                          location='ligand', orig_atom=self.Mapper.id_to_atom(a_orig_idx)))
                if n_atoms_atomicnum.count(8) == 2:  # It's another phosphor-containing group #@todo (correct name?)
                    for neighbor in [n for n in n_atoms if n.GetAtomicNum() == 8]:
                        neighbor_orig_idx = self.Mapper.mapid(neighbor.GetIdx(), mtype='ligand', bsid=self.bsid)
                        a_set.append(data(atom=pybel.Atom(neighbor), atom_orig_idx=neighbor_orig_idx, type='O',
                                          fgroup='phosphor.other', restype=self.hetid,
                                          resnr=self.position,
                                          reschain=self.chain, location='ligand',
                                          orig_atom=self.Mapper.id_to_atom(a_orig_idx)))
            if a.atomicnum == 7:  # It's a nitrogen atom
                if n_atoms_atomicnum.count(6) == 2:  # It's imidazole/pyrrole or similar
                    a_set.append(data(atom=a, atom_orig_idx=a_orig_idx, type='N', fgroup='imidazole/pyrrole',
                                      restype=self.hetid, resnr=self.position, reschain=self.chain,
                                      location='ligand', orig_atom=self.Mapper.id_to_atom(a_orig_idx)))
            if a.atomicnum == 16:  # It's a sulfur atom
                if True in [n.IsAromatic() for n in n_atoms] and not a.OBAtom.IsAromatic():  # Thiolate
                    a_set.append(data(atom=a, atom_orig_idx=a_orig_idx, type='S', fgroup='thiolate',
                                      restype=self.hetid, resnr=self.position, reschain=self.chain,
                                      location='ligand', orig_atom=self.Mapper.id_to_atom(a_orig_idx)))
                if set(n_atoms_atomicnum) == {26}:  # Sulfur in Iron sulfur cluster
                    a_set.append(data(atom=a, atom_orig_idx=a_orig_idx, type='S', fgroup='iron-sulfur.cluster',
                                      restype=self.hetid, resnr=self.position, reschain=self.chain,
                                      location='ligand', orig_atom=self.Mapper.id_to_atom(a_orig_idx)))

        return a_set


def _validate_mmcif_chains(obmol, chains):
    """Validate direct-CIF chain groups against Open Babel residues."""
    if (
        not isinstance(chains, (list, tuple))
        or len(chains) != 2
        or any(not isinstance(group, (list, tuple)) or not group for group in chains)
        or any(
            not isinstance(chain, str)
            or not chain
            or chain != chain.strip()
            for group in chains
            for chain in group
        )
    ):
        raise ValueError(
            "Direct mmCIF --chains requires non-empty receptor "
            "and ligand chain groups"
        )

    receptor_chains, ligand_chains = chains

    if (
        len(set(receptor_chains)) != len(receptor_chains)
        or len(set(ligand_chains)) != len(ligand_chains)
    ):
        raise ValueError("Direct mmCIF --chains contains duplicate chain IDs")

    overlap = set(receptor_chains) & set(ligand_chains)
    if overlap:
        raise ValueError(
            "Direct mmCIF receptor and ligand chains overlap: "
            f"{sorted(overlap)}"
        )

    residues = list(pybel.ob.OBResidueIter(obmol))
    receptor_available = {
        res.GetChain()
        for res in residues
        if res.GetResidueProperty(0)
    }
    # Match getpeptides() with KEEPMOD disabled. Require a non-water
    # residue with at least one heavy atom that can actually be extracted.
    ligand_available = {
        res.GetChain()
        for res in residues
        if not res.GetResidueProperty(9)
        and not LigandFinder.is_het_residue(res)
        and any(
            atom.GetAtomicNum() != 1
            for atom in pybel.ob.OBResidueAtomIter(res)
        )
    }

    missing_receptors = set(receptor_chains) - receptor_available
    missing_ligands = set(ligand_chains) - ligand_available
    if missing_receptors or missing_ligands:
        raise ValueError(
            "Direct mmCIF --chains could not find eligible Open Babel "
            f"chains: receptor={sorted(missing_receptors)}, "
            f"ligand={sorted(missing_ligands)}"
        )


def _validate_mmcif_intra(obmol, chain):
    """--intra needs a polymer chain with extractable heavy atoms (the same
    residues getpeptides() would collect)."""
    if not isinstance(chain, str) or not chain or chain != chain.strip():
        raise ValueError("Direct mmCIF --intra requires one chain ID")
    available = {
        res.GetChain()
        for res in pybel.ob.OBResidueIter(obmol)
        if not res.GetResidueProperty(9)
        and not LigandFinder.is_het_residue(res)
        and any(a.GetAtomicNum() != 1
                for a in pybel.ob.OBResidueAtomIter(res))
    }
    if chain not in available:
        raise ValueError(
            f"Direct mmCIF --intra chain {chain!r} has no polymer residues "
            f"(chains with polymer residues: {sorted(available)})")


def _validate_mmcif_regions(obmol, regions):
    """Check --regions against the analysed (author-numbered) structure.

    Raises if a chain of a region has no polymer residue among the requested
    numbers (typo, wrong chain, water/ligand numbers). Individual missing
    numbers, e.g. unmodelled residues inside a range, only produce a
    warning, as on the PDB route. Returns {region label: missing numbers}."""
    available = {}
    for res in pybel.ob.OBResidueIter(obmol):
        if res.GetResidueProperty(0) and not LigandFinder.is_het_residue(res):
            available.setdefault(res.GetChain(), set()).add(res.GetNum())
    missing = {}
    for ligand_region, receptor_region in regions:
        for name, region in (("ligand", ligand_region),
                             ("receptor", receptor_region)):
            for chain, numbers in (region or {}).items():
                present = available.get(chain, set())
                if not any(n in present for n in numbers):
                    lo, hi = min(numbers), max(numbers)
                    span = str(lo) if lo == hi else f"{lo}-{hi}"
                    raise ValueError(
                        f"--regions {name} region {chain}:{span} matches no "
                        "polymer residue of the analysed structure (chains "
                        f"with polymer residues: {sorted(available)}). Use "
                        "author chain IDs and numbers; residues with "
                        "insertion codes are renumbered (see the log)")
                gone = sorted(set(numbers) - present)
                if gone:
                    missing[f"{name} {chain}"] = gone
    for label, numbers in missing.items():
        logger.warning(
            f"--regions {label}: {len(numbers)} requested residue number(s) "
            f"not present as polymer residues: {numbers[:10]}"
            f"{' ...' if len(numbers) > 10 else ''}")
    return missing


def _author_chain_map(obmol, cif_meta, chain_relabel):
    """Open Babel chain letter -> author chain, from the normalization map.

    chain_relabel maps author chain -> Open Babel letter. Refuses unless it
    agrees with the first-appearance rule and with the letters actually
    present in the molecule."""
    from plip.structure.cif_metadata import expected_ob_chains
    if expected_ob_chains(cif_meta) != chain_relabel:
        raise ValueError(
            "chain relabelling: normalization map "
            f"{chain_relabel} disagrees with expected Open Babel chains "
            f"{expected_ob_chains(cif_meta)}")
    ob_to_author = {v: k for k, v in chain_relabel.items()}
    if len(ob_to_author) != len(chain_relabel):
        raise ValueError("chain relabelling: map is not one-to-one")
    if any(len(a) != 1 or not a.isascii() or not a.isalnum()
           for a in ob_to_author.values()):
        raise ValueError(
            "chain relabelling: author chains must be single alphanumeric "
            f"characters, got {sorted(ob_to_author.values())}")
    present = {r.GetChain() for r in pybel.ob.OBResidueIter(obmol)}
    missing = present - set(ob_to_author)
    if missing:
        raise ValueError(
            f"chain relabelling: Open Babel chains {sorted(missing)} are "
            "not in the normalization map")
    return ob_to_author


def _apply_author_chains(obmol, ob_to_author):
    """Rename every residue's chain; the mapping is fixed beforehand, so
    swapped letters cannot collide."""
    for residue in pybel.ob.OBResidueIter(obmol):
        residue.SetChain(ob_to_author[residue.GetChain()])


def _read_mmcif_modres(path):
    """Component IDs of modified residues from _pdbx_struct_mod_residue.

    Equivalent to the residue names on the PDB route's MODRES records.
    """
    from gemmi import cif
    block = cif.read(str(path)).sole_block()
    for tag in ("label_comp_id", "auth_comp_id"):
        table = block.find("_pdbx_struct_mod_residue.", [tag])
        if len(table) > 0:
            names = {cif.as_string(row[0]).strip() for row in table}
            return {n for n in names if n not in ("", ".", "?")}
    return set()


class PDBComplex:
    """Contains a collection of objects associated with a PDB complex, i.e. one or several ligands and their binding
    sites as well as information about the pliprofiler between them. Provides functions to load and prepare input files
    such as PDB files.
    """

    def __init__(self) -> None:
        self.interaction_sets = {}  # Dictionary with site identifiers as keys and object as value
        self.protcomplex = None
        self.filetype = None
        self.atoms = {}  # Dictionary of Pybel atoms, accessible by their idx
        self.sourcefiles = {}
        self.information = {}
        self.corrected_pdb = ''
        self._output_path = tempfile.gettempdir()
        self.pymol_name = None
        self.modres = set()
        self.resis = []
        self.altconf = []  # Atom idx of atoms with alternate conformations
        self.covalent = []  # Covalent linkages between ligands and protein residues/other ligands
        self.excluded = []  # Excluded ligands
        self.Mapper = Mapper()
        self.ligands = []

    def __str__(self) -> str:
        formatted_lig_names = [":".join([x.hetid, x.chain, str(x.position)]) for x in self.ligands]
        return "Protein structure %s with ligands:\n" % (self.pymol_name) + "\n".join(
            [lig for lig in formatted_lig_names])

    def load_pdb(self, pdbpath: str, as_string: bool = False) -> None:
        """Loads a pdb file with protein AND ligand(s), separates and prepares them.
        If specified 'as_string', the input is a PDB string instead of a path."""
        if as_string:
            self.sourcefiles['pdbcomplex.original'] = None
            self.sourcefiles['pdbcomplex'] = None
            self.sourcefiles['pdbstring'] = pdbpath
        else:
            self.sourcefiles['pdbcomplex.original'] = pdbpath
            self.sourcefiles['pdbcomplex'] = pdbpath
        self.information['pdbfixes'] = False
        pdbparser = PDBParser(pdbpath, as_string=as_string)  # Parse PDB file to find errors and get additional data
        # #@todo Refactor and rename here
        self.Mapper.proteinmap = pdbparser.proteinmap
        self.Mapper.reversed_proteinmap = {v: k for k, v in self.Mapper.proteinmap.items()}
        self.modres = pdbparser.modres
        self.covalent = pdbparser.covalent
        self.altconf = pdbparser.altconformations
        self.corrected_pdb = pdbparser.corrected_pdb

        if not config.PLUGIN_MODE:
            if pdbparser.num_fixed_lines > 0:
                logger.info(f'{pdbparser.num_fixed_lines} lines automatically fixed in PDB input file')
                # Save modified PDB file
                if not as_string:
                    basename = os.path.basename(pdbpath).split('.')[0]
                else:
                    basename = "from_stdin"
                pdbpath_fixed = tmpfile(prefix='plipfixed.' + basename + '_', direc=self.output_path)
                create_folder_if_not_exists(self.output_path)
                self.sourcefiles['pdbcomplex'] = pdbpath_fixed
                self.corrected_pdb = re.sub(r'[^\x00-\x7F]+', ' ', self.corrected_pdb)  # Strip non-unicode chars
                if not config.NOFIXFILE:  # Only write to file if this option is not activated
                    with open(pdbpath_fixed, 'w') as f:
                        f.write(self.corrected_pdb)
                self.information['pdbfixes'] = True

        if not as_string:
            self.sourcefiles['filename'] = os.path.basename(self.sourcefiles['pdbcomplex'])
            self.protcomplex, self.filetype = read_pdb(self.corrected_pdb, as_string= (self.corrected_pdb != pdbpath)) # self.corrected_pdb may fallback to pdbpath
        else:
            self.protcomplex, self.filetype = read_pdb(self.corrected_pdb, as_string=True)

        # Update the model in the Mapper class instance
        self.Mapper.original_structure = self.protcomplex.OBMol
        logger.info('PDB structure successfully read')

        # Determine (temporary) PyMOL Name from Filename
        self.pymol_name = pdbpath.split('/')[-1].split('.')[0] + '-Protein'
        # Replace characters causing problems in PyMOL
        self.pymol_name = self.pymol_name.replace(' ', '').replace('(', '').replace(')', '').replace('-', '_')
        # But if possible, name it after PDBID in Header
        if 'HEADER' in self.protcomplex.data:  # If the PDB file has a proper header
            potential_name = self.protcomplex.data['HEADER'][56:60].lower()
            if extract_pdbid(potential_name) != 'UnknownProtein':
                self.pymol_name = potential_name
        logger.debug(f'PyMOL name set as: {self.pymol_name}')

        # Extract and prepare ligands
        ligandfinder = LigandFinder(self.protcomplex, self.altconf, self.modres, self.covalent, self.Mapper)
        self.ligands = ligandfinder.ligands
        self.excluded = ligandfinder.excluded

        # decide whether to add polar hydrogens
        if not config.NOHYDRO:
            if not as_string:
                basename = os.path.basename(pdbpath).split('.')[0]
            else:
                basename = "from_stdin"
            self.protcomplex.OBMol.AddPolarHydrogens()
            output_path = os.path.join(self._output_path, f'{basename}_protonated.pdb')
            self.protcomplex.write('pdb', output_path, overwrite=True)
            logger.info(f'protonated structure written to {output_path}')
        else:
            logger.warning('no polar hydrogens will be assigned (make sure your structure contains hydrogens)')

        for atm in self.protcomplex:
            self.atoms[atm.idx] = atm

        if len(self.excluded) != 0:
            logger.info(f'excluded molecules as ligands: {self.excluded}')

        if config.DNARECEPTOR and config.KEEPMOD:
            self.resis = [obres for obres in pybel.ob.OBResidueIter(
                self.protcomplex.OBMol) if obres.GetName() in config.DNA + config.RNA
                ] + [obres for obres in pybel.ob.OBResidueIter(
                    self.protcomplex.OBMol) if obres.GetResidueProperty(0) or obres.GetName() in self.modres]
        elif config.DNARECEPTOR:
            self.resis = [obres for obres in pybel.ob.OBResidueIter(
                self.protcomplex.OBMol) if obres.GetName() in config.DNA + config.RNA
                          ] + [obres for obres in pybel.ob.OBResidueIter(
                self.protcomplex.OBMol) if obres.GetResidueProperty(0)]
        elif config.KEEPMOD:
            self.resis = [obres for obres in pybel.ob.OBResidueIter(
                self.protcomplex.OBMol) if obres.GetResidueProperty(0) or obres.GetName() in self.modres]
        else:
            self.resis = [obres for obres in pybel.ob.OBResidueIter(
                self.protcomplex.OBMol) if obres.GetResidueProperty(0)]

        num_ligs = len(self.ligands)
        if num_ligs == 1:
            logger.info('analyzing one ligand')
        elif num_ligs > 1:
            logger.info(f'analyzing {num_ligs} ligands')
        else:
            logger.info(f'structure contains no ligands')

        if as_string or pdbparser.pdb_file_was_corrected:
            self.sourcefiles['pdbstring'] = self.corrected_pdb
        else:
            self.sourcefiles['pdbstring'] = open(pdbpath, 'r').read()

    def load_mmcif_openbabel(self, cifpath):
        """Experimentally load a local mmCIF directly through Open Babel.

        Uses Open Babel atom indices and residue/chain identifiers, not
        necessarily the identifiers from the CIF. Without CIF_NORMALIZE,
        model selection, alternate locations and insertion codes are not
        independently validated (such files are refused). With
        CIF_NORMALIZE, a normalized copy is analysed and every change is
        logged; CIF_AUTHOR_IDS additionally writes author identifiers and
        renumbers insertion-code residues. Modified residues are read from
        _pdbx_struct_mod_residue and excluded as ligands. _struct_conn
        covalent and metal links merge linked ligands into composite
        ligands. Bond orders are perceived from geometry.

        Supports experimental analysis, reports and visualization.
        CIF visualization validates atom mapping against PyMOL at runtime.
        """
        if self.protcomplex is not None:
            raise ValueError("Use a new PDBComplex for each structure")

        if config.MODEL != 1:
            raise ValueError(
                "Direct mmCIF loading does not support model selection"
            )

        if config.CIF_NORMALIZE and config.NOHYDRO:
            raise ValueError(
                "--nohydro is not supported together with --cif-normalize: "
                "the normalized copy has its input hydrogens removed and "
                "ligand valences are degraded without polar hydrogens"
            )

        if config.REGIONS is not None and not config.CIF_AUTHOR_IDS:
            raise ValueError(
                "Direct mmCIF --regions requires --cif-normalize and "
                "--cif-author-ids, so that chain letters and residue "
                "numbers are the author identifiers"
            )

        if (
            config.ALTLOC
            or config.KEEPMOD
        ):
            raise ValueError(
                "Direct mmCIF loading currently supports only default "
                "small-molecule, peptide-chain, intra-chain, chain-pair and region modes"
            )

        cifpath = os.fsdecode(cifpath)
        if "mcif" not in pybel.informats:
            raise RuntimeError(
                "Open Babel's macromolecular CIF reader (mcif) is unavailable"
            )

        try:
            # Metadata-only checks first: refuse multi-model, altloc,
            # insertion-code and chain-overflow files before Open Babel
            # spends time reading them.
            from plip.structure.cif_metadata import (
                NormalizePolicy, normalize_cif, precheck_cif)
            read_path = cifpath
            chain_relabel = None
            if config.CIF_NORMALIZE:
                # Analyse a normalized copy and keep it next to the reports,
                # so the analysed input is documented and reproducible.
                create_folder_if_not_exists(self.output_path)
                stem = os.path.splitext(os.path.basename(cifpath))[0]
                read_path = os.path.join(
                    self.output_path, f"{stem}_normalized.cif")
                # Input hydrogens are stripped (as the PDB route does)
                # unless the user asked to keep them with --nohydro.
                norm_report = normalize_cif(
                    cifpath, read_path,
                    NormalizePolicy(True, True, not config.NOHYDRO,
                                    config.CIF_AUTHOR_IDS,
                                    config.CIF_AUTHOR_IDS))
                self.information['cif_normalization'] = norm_report.summary()
                self.information['cif_author_ids'] = config.CIF_AUTHOR_IDS
                chain_relabel = norm_report.chain_relabel
                self.information['cif_insertion_map'] = (
                    norm_report.insertion_map or {})
                if norm_report.insertion_map:
                    logger.info(
                        'insertion-code renumbering (author -> analysed '
                        f'number): {norm_report.insertion_map}')
                logger.warning(f"mmCIF normalization: {norm_report.summary()}; "
                               f"analysing {read_path}")
            cif_meta = precheck_cif(read_path)
            molecule = next(pybel.readfile("mcif", read_path))
        except StopIteration as exc:
            raise ValueError("Open Babel returned no molecule for the CIF") from exc

        obmol = molecule.OBMol
        if obmol.NumAtoms() == 0:
            raise ValueError("Open Babel returned a molecule with no atoms")

        # PLIP uses chain and residue number as identity in several places.
        seen_residues = set()
        for residue in pybel.ob.OBResidueIter(obmol):
            key = (residue.GetChain(), residue.GetNum())
            if key in seen_residues:
                raise ValueError(
                    f"Open Babel residue identifier collision: {key!r}"
                )
            seen_residues.add(key)

        # Read-only validation of the CIF against Open Babel's reading of it.
        # Refuses Open Babel atomic number 0, unsupported models/altlocs/
        # insertion codes, residue merges and ambiguous chain requests.
        from plip.structure.cif_metadata import validate_direct_cif
        requested_chains = [
            chain for group in (config.CHAINS or ()) for chain in group
        ] + list(config.PEPTIDES or ()) + (
            [config.INTRA] if config.INTRA is not None else [])
        relabel = chain_relabel is not None
        _, cif_issues = validate_direct_cif(
            cifpath, obmol, () if relabel else requested_chains,
            meta=cif_meta)
        for issue in cif_issues:
            if issue.severity == "warning" and not (
                    relabel and issue.code == "OB_CHAIN_ORDINAL_DIFFERS"):
                logger.warning(f"mmCIF check {issue.code}: {issue.message}")

        if relabel:
            from plip.structure.cif_metadata import author_to_ob_chains
            unknown = sorted(set(requested_chains)
                             - set(author_to_ob_chains(cif_meta)))
            if unknown:
                raise ValueError(
                    "requested chains are not polymer author chains in "
                    f"this file: {unknown}")
            ob_to_author = _author_chain_map(obmol, cif_meta, chain_relabel)
            _apply_author_chains(obmol, ob_to_author)
            self.information['cif_chain_map'] = dict(chain_relabel)
            changed = {k: v for k, v in ob_to_author.items() if k != v}
            logger.info(
                "chain letters set to author chain IDs"
                + (f" (Open Babel -> author: {changed})" if changed
                   else " (identical to Open Babel's)"))

        if config.CHAINS is not None:
            _validate_mmcif_chains(obmol, config.CHAINS)
        if config.REGIONS is not None:
            _validate_mmcif_regions(obmol, config.REGIONS)
        if config.INTRA is not None:
            _validate_mmcif_intra(obmol, config.INTRA)

        input_atoms = list(pybel.ob.OBMolAtomIter(obmol))
        for atom in input_atoms:
            if atom.GetResidue() is None:
                raise ValueError(
                    f"Open Babel atom {atom.GetIdx()} has no residue"
                )

        if not config.NOHYDRO:
            if any(atom.GetAtomicNum() == 1 for atom in input_atoms):
                raise ValueError(
                    "Direct mmCIF hydrogen assignment has not been tested "
                    "with input hydrogens; set config.NOHYDRO to retain them"
                )

            assign_h = getattr(
                pybel.ob, "OBAtomAssignTypicalImplicitHydrogens", None
            )
            if assign_h is None:
                raise RuntimeError(
                    "Open Babel does not expose "
                    "OBAtomAssignTypicalImplicitHydrogens"
                )

            # For the tested mcif inputs, Open Babel returned zero implicit
            # H counts. Assign typical H before copying ligand substructures.
            for atom in input_atoms:
                assign_h(atom)

        from plip.structure.cif_metadata import CIF_BOND_ORDER_NOTE
        logger.warning(
            "Experimental direct mmCIF loading uses Open Babel identifiers. "
            "Modified residues are only excluded as ligands, and "
            "_struct_conn links are only used for composite ligands; "
            "without --cif-normalize, models, alternate "
            "locations and insertion codes are not either (with it, every "
            "change is logged). Chemistry and results require validation."
        )
        logger.warning(CIF_BOND_ORDER_NOTE)

        self.protcomplex = molecule
        self.filetype = "mcif"
        self.sourcefiles["cifcomplex"] = read_path
        self.sourcefiles["filename"] = os.path.basename(cifpath)
        self.pymol_name = os.path.splitext(os.path.basename(cifpath))[0]
        self.pymol_name = (
            self.pymol_name.replace(" ", "")
            .replace("(", "").replace(")", "").replace("-", "_")
        )

        # Identity mapping is to Open Babel's input indices, not CIF
        # _atom_site.id values.
        indices = [atom.GetIdx() for atom in input_atoms]
        self.Mapper.proteinmap = {idx: idx for idx in indices}
        self.Mapper.reversed_proteinmap = {idx: idx for idx in indices}
        self.Mapper.original_structure = obmol

        # No CIF metadata adapter exists yet for altlocs.
        self.altconf = []
        # _struct_conn covale/metalc rows play the role of LINK records, so
        # linked ligands (e.g. ADP + Mg, glycans, ligand + metal) become
        # composite ligands as on the PDB route.
        from plip.structure.cif_metadata import (
            extract_ob_atoms, link_residue_pairs)
        link_pairs, link_skipped = link_residue_pairs(
            cif_meta, extract_ob_atoms(obmol))
        self.covalent = [
            CovalentLink(id1=a[0], chain1=a[1], pos1=a[2], conf1='',
                         id2=b[0], chain2=b[1], pos2=b[2], conf2='')
            for _, a, b in link_pairs]
        if link_pairs or link_skipped:
            logger.info(f"{len(link_pairs)} _struct_conn links used for "
                        f"composite ligands, {link_skipped} skipped "
                        "(symmetry mates or unresolved)")
        # Modified residues are not ligands, as on the PDB route (MODRES).
        self.modres = _read_mmcif_modres(read_path)
        if self.modres:
            logger.info(f"modified residues excluded as ligands: "
                        f"{sorted(self.modres)}")

        finder = LigandFinder(
            molecule, self.altconf, self.modres, self.covalent, self.Mapper
        )
        self.ligands = finder.ligands
        self.excluded = finder.excluded

        if not config.NOHYDRO:
            if not obmol.AddPolarHydrogens():
                raise RuntimeError("Open Babel polar hydrogen addition failed")
            if obmol.NumAtoms() == len(input_atoms):
                logger.warning(
                    "Open Babel added no polar hydrogens; inspect the input "
                    "and hydrogen-bond results"
                )
        else:
            logger.warning(
                "No polar hydrogens will be assigned; ensure the input "
                "contains hydrogens if needed"
            )

        self.atoms = {atom.idx: atom for atom in molecule}
        # With --dnareceptor, nucleotides are receptor residues (as on the
        # PDB route); they are recognised by name, because Open Babel gives
        # short residue names (DA, DC, A, ...) the UNK key.
        self.resis = [
            residue for residue in pybel.ob.OBResidueIter(obmol)
            if residue.GetResidueProperty(0)
            or (config.DNARECEPTOR
                and residue.GetName() in config.DNA + config.RNA)
        ]

    def analyze(self) ->None:
        """Triggers analysis of all complexes in structure"""
        for ligand in self.ligands:
            self.characterize_complex(ligand)

    def characterize_complex(self, ligand: LigandRecord) -> None:
        """Handles all basic functions for characterizing the interactions for one ligand"""

        single_sites = []
        for member in ligand.members:
            single_sites.append(':'.join([str(x) for x in member]))
        site = ' + '.join(single_sites)
        site = site if not len(site) > 20 else site[:20] + '...'
        longname = ligand.longname if not len(ligand.longname) > 20 else ligand.longname[:20] + '...'
        ligtype = 'unspecified type' if ligand.type == 'UNSPECIFIED' else ligand.type
        ligtext = f'{longname} [{ligtype}] -- {site}'
        logger.info(f'processing ligand {ligtext}')
        if ligtype == 'PEPTIDE':
            logger.info(f'chain {ligand.chain} will be processed in [PEPTIDE / INTER-CHAIN] mode')
        if ligtype == 'INTRA':
            logger.info(f'chain {ligand.chain} will be processed in [INTRA-CHAIN] mode')
        any_in_biolip = len(set([x[0] for x in ligand.members]).intersection(config.biolip_list)) != 0

        if ligtype not in ['POLYMER', 'DNA', 'ION', 'DNA+ION', 'RNA+ION', 'SMALLMOLECULE+ION'] and any_in_biolip:
            logger.info('may be biologically irrelevant')

        lig_obj = Ligand(self, ligand)
        cutoff = lig_obj.max_dist_to_center + config.BS_DIST

        resis = self.resis
        if config.KEEPMOD:
            resis = self.exclude_ligand_modresidues(lig_obj.members, resis)

        bs_res = self.extract_bs(cutoff, lig_obj.centroid, resis, lig_obj.regions)
        # Get a list of all atoms belonging to the binding site, search by idx
        bs_atoms = [self.atoms[idx] for idx in [i for i in self.atoms.keys()
                                                if self.atoms[i].OBAtom.GetResidue().GetIdx() in bs_res]
                    if idx in self.Mapper.proteinmap and self.Mapper.mapid(idx, mtype='protein') not in self.altconf]
        if ligand.type == 'PEPTIDE' and not config.REGIONS:
            # If peptide, don't consider the peptide chain as part of the protein binding site
            bs_atoms = [a for a in bs_atoms if a.OBAtom.GetResidue().GetChain() != lig_obj.chain]
        if ligand.type == 'INTRA':
            # Interactions within the chain
            bs_atoms = [a for a in bs_atoms if a.OBAtom.GetResidue().GetChain() == lig_obj.chain]
        # Refine binding site atom selection with exact threshold
        bs_atoms_refined, min_dist = _refine_binding_site(bs_atoms, ligand.mol.atoms, config.BS_DIST)
        num_bs_atoms = len(bs_atoms_refined)
        logger.info(f'binding site atoms in vicinity ({config.BS_DIST} A max. dist: {num_bs_atoms})')

        bs_obj = BindingSite(bs_atoms_refined, self.protcomplex, self, self.altconf, min_dist, self.Mapper, lig_obj.regions)
        pli_obj = PLInteraction(lig_obj, bs_obj, self)
        self.interaction_sets[ligand.mol.title] = pli_obj

    def exclude_ligand_modresidues(
        self,
        ligmembers: list[LigandMember],
        resis: list[OBResidue],
    ) -> list[OBResidue]:
        """If the ligand contains modified residues, exclude these from the receptor residues."""
        lig_modres = [member for member in ligmembers if member[0] in self.modres]
        if lig_modres:
            return [obres for obres in resis if
                    not (obres.GetName(), obres.GetChain(), int32_to_negative(obres.GetNum())) in lig_modres]
        else:
            return resis

    def extract_bs(
        self,
        cutoff: float,
        ligcentroid: list[float],
        resis: list[OBResidue],
        regions: RegionPair | None = None,
    ) -> list[int]:
        """Return list of ids from residues belonging to the binding site"""
        return [obres.GetIdx() for obres in resis if self.res_belongs_to_bs(obres, cutoff, ligcentroid, regions)]

    @staticmethod
    def res_belongs_to_bs(
        res: OBResidue,
        cutoff: float,
        ligcentroid: list[float],
        regions: RegionPair | None = None,
    ) -> bool:
        """Check for each residue if its centroid is within a certain distance to the ligand centroid.
        Additionally checks if a residue belongs to a chain restricted by the user (e.g. by defining a peptide chain)"""
        rescentroid = centroid([(atm.x(), atm.y(), atm.z()) for atm in pybel.ob.OBResidueAtomIter(res)])
        # Check geometry
        near_enough = True if euclidean3d(rescentroid, ligcentroid) < cutoff else False
        #Todo: Test if properly working
        # Add restriction via chains flag
        return near_enough and residue_belongs_to_receptor(res, regions)

    def get_atom(self, idx: int) -> pybel.Atom:
        return self.atoms[idx]

    @property
    def output_path(self) -> str:
        return self._output_path

    @output_path.setter
    def output_path(self, path: str) -> None:
        self._output_path = tilde_expansion(path)
