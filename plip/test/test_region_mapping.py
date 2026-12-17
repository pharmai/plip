"""Regression test for atom-map collisions between overlapping regions."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from plip.basic import config
from plip.structure.preparation import Ligand, PDBComplex


FIXTURE = Path(__file__).resolve().parent / "pdb" / "synthetic_regions.pdb"

# Both regions start at A:10, but the remainder differs.
REGION_A = ({"A": [10, 12]}, None)
REGION_B = ({"A": [10, 11, 13]}, None)


def coordinate_key(coords):
    return tuple(round(float(value), 3) for value in coords)


def read_fixture_atoms():
    """Index the synthetic PDB records independently by unique coordinates."""
    records = {}
    for line in FIXTURE.read_text(encoding="ascii").splitlines():
        if not line.startswith("ATOM  "):
            continue

        coords = coordinate_key(
            (line[30:38], line[38:46], line[46:54])
        )
        if coords in records:
            raise AssertionError(f"Duplicate fixture coordinates: {coords}")

        records[coords] = {
            "serial": int(line[6:11]),
            "name": line[12:16].strip(),
            "resname": line[17:20].strip(),
            "chain": line[21],
            "resnum": int(line[22:26]),
            "element": line[76:78].strip(),
        }
    return records


class RegionMappingTests(unittest.TestCase):
    def analyze_mappings(self, regions):
        self.assertTrue(FIXTURE.is_file(), f"Missing fixture: {FIXTURE}")
        fixture_atoms = read_fixture_atoms()
        self.assertEqual(len(fixture_atoms), 20)

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.multiple(
                config,
                REGIONS=regions,
                PEPTIDES=[],
                CHAINS=None,
                INTRA=None,
                NOHYDRO=True,
                NOPDBCANMAP=True,
                NOFIX=False,
                NOFIXFILE=True,
                PLUGIN_MODE=False,
                ALTLOC=False,
                KEEPMOD=False,
                DNARECEPTOR=False,
                MODEL=1,
            ),
        ):
            mol = PDBComplex()
            mol.output_path = tmp
            mol.load_pdb(str(FIXTURE))

            self.assertEqual(len(mol.ligands), len(regions))
            results = {}

            for ligand in mol.ligands:
                title = ligand.mol.title
                selected_residues = tuple(ligand.regions[0]["A"])

                expected_coords = {
                    coords
                    for coords, record in fixture_atoms.items()
                    if record["chain"] == "A"
                    and record["resnum"] in selected_residues
                }
                actual_coords = {
                    coordinate_key(atom.coords)
                    for atom in ligand.mol.atoms
                }
                self.assertEqual(actual_coords, expected_coords)

                # The fixed code stores each region map under its full title.
                self.assertIn(title, mol.Mapper.ligandmaps)
                atom_map = mol.Mapper.ligandmaps[title]
                self.assertEqual(
                    set(atom_map), {atom.idx for atom in ligand.mol.atoms}
                )
                self.assertEqual(len(set(atom_map.values())), len(atom_map))

                mapped_serials = {}
                for atom in ligand.mol.atoms:
                    coords = coordinate_key(atom.coords)
                    expected = fixture_atoms[coords]

                    # Check the complete ligand -> source -> PDB serial path.
                    original_serial = mol.Mapper.mapid(
                        atom.idx, mtype="ligand", bsid=title
                    )
                    self.assertEqual(original_serial, expected["serial"])

                    source_idx = atom_map[atom.idx]
                    source = mol.protcomplex.OBMol.GetAtom(source_idx)
                    self.assertIsNotNone(source)
                    self.assertEqual(
                        coordinate_key((source.GetX(), source.GetY(), source.GetZ())),
                        coords,
                    )
                    self.assertEqual(source.GetAtomicNum(), atom.atomicnum)

                    residue = source.GetResidue()
                    self.assertIsNotNone(residue)
                    self.assertEqual(residue.GetName().strip(), expected["resname"])
                    self.assertEqual(residue.GetChain(), expected["chain"])
                    self.assertEqual(residue.GetNum(), expected["resnum"])
                    self.assertEqual(
                        residue.GetAtomID(source).strip(), expected["name"]
                    )
                    mapped_serials[coords] = original_serial

                # Exercise the lookup key used during ligand characterization,
                # not only the map storage.
                lig_obj = Ligand(mol, ligand)
                self.assertEqual(lig_obj.bsid, title)

                results[selected_residues] = mapped_serials

            return results

    def test_overlapping_regions_in_both_orders(self):
        individual = {}
        individual.update(self.analyze_mappings([REGION_A]))
        individual.update(self.analyze_mappings([REGION_B]))

        self.assertEqual(set(individual), {(10, 12), (10, 11, 13)})

        for regions in (
            [REGION_A, REGION_B],
            [REGION_B, REGION_A],
        ):
            with self.subTest(regions=regions):
                self.assertEqual(self.analyze_mappings(regions), individual)


if __name__ == "__main__":
    unittest.main()
