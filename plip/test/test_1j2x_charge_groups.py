"""Diagnose and test charged residue groups in the 1J2X peptide case."""

import re
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from openbabel import pybel

from plip.basic import config
from plip.structure.preparation import BindingSite, Ligand, PDBComplex


TEST_DIR = Path(__file__).resolve().parent
PDB_FILE = TEST_DIR / "pdb" / "1J2X.pdb"
CIF_FILE = TEST_DIR / "cif" / "1J2X.cif"

# These identifiers reflect the numbering observed in the two PLIP runs.
TARGETS = {
    "pdb": {
        "receptor": ("A", 471, "LYS", ("N", "NZ")),
        "peptide": ("B", 947, "ASP", ("O", "OD1", "OD2")),
    },
    "mcif": {
        "receptor": ("A", 27, "LYS", ("N", "NZ")),
        "peptide": ("B", 4, "ASP", ("O", "OD1", "OD2")),
    },
}

CONFIG = {
    "MODEL": 1,
    "PEPTIDES": ["B"],
    "INTRA": None,
    "CHAINS": None,
    "REGIONS": None,
    "ALTLOC": False,
    "DNARECEPTOR": False,
    "KEEPMOD": False,
    "NOHYDRO": False,
    "NOPDBCANMAP": True,
}


def write_case_fixed_copy(src, dst):
    """TEST ONLY: rewrite the HETATM type_symbol ZN -> Zn.

    Open Babel 3.1.1's mcif reader looks elements up case-sensitively, so
    uppercase ZN gets atomic number 0 and plip.structure.cif_metadata
    refuses the file. This is not a production workaround.
    """
    out = []
    for line in Path(src).read_text(encoding="utf-8").splitlines(keepends=True):
        if line.startswith("HETATM"):
            line = re.sub(r"^(HETATM\s+\d+\s+)ZN\b", r"\1Zn", line)
        out.append(line)
    Path(dst).write_text("".join(out), encoding="utf-8")


def require_fixture(path):
    if not path.is_file():
        raise FileNotFoundError(f"Missing fixture: {path}")


def load_with_plip(fmt, path, output_dir):
    complex_ = PDBComplex()
    complex_.output_path = str(output_dir)

    if fmt == "pdb":
        complex_.load_pdb(str(path))
    else:
        fixed = Path(output_dir) / (Path(path).stem + "_case_fixed.cif")
        write_case_fixed_copy(path, fixed)
        complex_.load_mmcif_openbabel(str(fixed))

    if len(complex_.ligands) != 1:
        raise AssertionError(
            f"{fmt}: expected one peptide ligand, got {len(complex_.ligands)}"
        )

    ligand = complex_.ligands[0]
    if ligand.type != "PEPTIDE" or ligand.chain != "B":
        raise AssertionError(
            f"{fmt}: unexpected ligand type/chain: "
            f"{ligand.type!r}, {ligand.chain!r}"
        )
    if len(ligand.members) != 18:
        raise AssertionError(
            f"{fmt}: expected 18 peptide residues, got {len(ligand.members)}"
        )

    return complex_, ligand


def target_atoms(obmol, target):
    """Return requested atoms by residue and atom name, without using indices."""
    chain, number, residue_name, atom_names = target
    found = {}

    for res in pybel.ob.OBResidueIter(obmol):
        if (
            str(res.GetChain()) != chain
            or res.GetNum() != number
            or res.GetName().strip() != residue_name
        ):
            continue

        for atom in pybel.ob.OBResidueAtomIter(res):
            name = res.GetAtomID(atom).strip()
            if name in atom_names:
                if name in found:
                    raise AssertionError(f"Duplicate target atom: {target}, {name}")
                found[name] = (res, atom)

    missing = set(atom_names) - set(found)
    if missing:
        raise AssertionError(f"Missing atoms for {target}: {sorted(missing)}")
    return found


def show_properties(label, obmol, target):
    print(f"\n  {label}")
    atoms = target_atoms(obmol, target)
    for name in target[3]:
        res, atom = atoms[name]
        # Read the property before querying atom type or other chemistry.
        sidechain = bool(res.GetAtomProperty(atom, 8))
        coords = (atom.GetX(), atom.GetY(), atom.GetZ())
        print(
            f"    {res.GetName().strip()} {res.GetChain()}:{res.GetNum()} "
            f"{name:>3}  index={atom.GetIdx():4d}  "
            f"property_8={sidechain!s:5s}  "
            f"xyz=({coords[0]:.3f}, {coords[1]:.3f}, {coords[2]:.3f})"
        )


def atom_names(atoms):
    """Get names from Open Babel atoms associated with their own residues."""
    names = []
    for item in atoms:
        atom = item.OBAtom
        res = atom.GetResidue()
        if res is None:
            raise AssertionError("Charge-group atom has no residue")
        names.append(res.GetAtomID(atom).strip())
    return names


def diagnose():
    for fmt, path in (("pdb", PDB_FILE), ("mcif", CIF_FILE)):
        require_fixture(path)
        print(f"\n========== {fmt}: {path} ==========")

        # For PDB, mirror readmol's single-bond read and subsequent
        # bond-order perception. CIF uses Open Babel's direct mcif reader.
        if fmt == "pdb":
            raw = next(pybel.readfile("pdb", str(path), opt={"s": None}))
            raw.OBMol.PerceiveBondOrders()
        else:
            raw = next(pybel.readfile("mcif", str(path)))

        show_properties(
            "Open Babel read: receptor", raw.OBMol, TARGETS[fmt]["receptor"]
        )
        show_properties(
            "Open Babel read: peptide", raw.OBMol, TARGETS[fmt]["peptide"]
        )

        with tempfile.TemporaryDirectory(prefix="plip_1j2x_diag_") as tmp:
            with patch.multiple(config, **CONFIG):
                complex_, extracted = load_with_plip(fmt, path, tmp)
                show_properties(
                    "PLIP-loaded full molecule: receptor",
                    complex_.protcomplex.OBMol,
                    TARGETS[fmt]["receptor"],
                )
                show_properties(
                    "PLIP-loaded full molecule: peptide",
                    complex_.protcomplex.OBMol,
                    TARGETS[fmt]["peptide"],
                )
                show_properties(
                    "PLIP-extracted peptide copy",
                    extracted.mol.OBMol,
                    TARGETS[fmt]["peptide"],
                )


class Test1J2XChargeGroups(unittest.TestCase):
    def check_groups(self, fmt, path):
        require_fixture(path)

        with tempfile.TemporaryDirectory(prefix="plip_1j2x_test_") as tmp:
            with patch.multiple(config, **CONFIG):
                complex_, extracted = load_with_plip(fmt, path, tmp)

                # Exercise the existing receptor charge-selection method
                # without constructing a full interaction report.
                binding_site = BindingSite.__new__(BindingSite)
                binding_site.complex = complex_
                binding_site.Mapper = complex_.Mapper
                binding_site.regions = None
                binding_site.altconf = complex_.altconf
                receptor_groups = binding_site.find_charged(complex_.protcomplex)

                chain, number, resname, _ = TARGETS[fmt]["receptor"]
                receptor = [
                    group for group in receptor_groups
                    if group.reschain == chain
                    and group.resnr == number
                    and group.restype == resname
                    and group.type == "positive"
                ]
                self.assertEqual(len(receptor), 1, f"{fmt}: {receptor}")
                receptor_names = atom_names(receptor[0].atoms)
                self.assertEqual(
                    sorted(receptor_names),
                    ["NZ"],
                    f"{fmt}: LYS receptor charge group: {receptor_names}",
                )

                # Construct the real PLIP ligand object and inspect its
                # charged groups using original-molecule residue metadata.
                ligand = Ligand(complex_, extracted)
                chain, number, resname, _ = TARGETS[fmt]["peptide"]
                peptide = []
                for group in ligand.charged:
                    if group.type != "negative" or not group.orig_atoms:
                        continue
                    res = group.orig_atoms[0].OBAtom.GetResidue()
                    if (
                        res is not None
                        and str(res.GetChain()) == chain
                        and res.GetNum() == number
                        and res.GetName().strip() == resname
                    ):
                        peptide.append(group)

                self.assertEqual(len(peptide), 1, f"{fmt}: {peptide}")
                peptide_names = atom_names(peptide[0].orig_atoms)
                self.assertEqual(
                    sorted(peptide_names),
                    ["OD1", "OD2"],
                    f"{fmt}: ASP peptide charge group: {peptide_names}",
                )

    def test_original_cif_is_refused(self):
        require_fixture(CIF_FILE)
        with patch.multiple(config, **CONFIG):
            with self.assertRaises(ValueError) as ctx:
                PDBComplex().load_mmcif_openbabel(str(CIF_FILE))
        self.assertIn("OB_ELEMENT_UNRECOGNIZED", str(ctx.exception))

    def test_pdb_charge_groups(self):
        self.check_groups("pdb", PDB_FILE)

    def test_cif_charge_groups(self):
        self.check_groups("mcif", CIF_FILE)


if __name__ == "__main__":
    if sys.argv[1:] == ["--diagnose"]:
        diagnose()
    else:
        unittest.main()

