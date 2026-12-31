import unittest

from plip.test.helpers import pdb_path

from plip.structure.preparation import PDBComplex, PLInteraction
from plip.structure.records import WaterBridge


def water_bridge(acceptor: int, donor: int, w_angle: float, resnr: int, protisdon: bool = True) -> WaterBridge:
    """Build a water bridge of one water molecule, with only the fields used for refinement."""
    return WaterBridge(
        a=None, a_orig_idx=acceptor, atype='O2', d=None, d_orig_idx=donor, dtype='Nam',
        h=None, water=None, water_orig_idx=1, distance_aw=2.8, distance_dw=2.9,
        d_angle=160.0, w_angle=w_angle, type='first_deg', resnr=resnr, restype='ILE',
        reschain='A', resnr_l=900, restype_l='LIG', reschain_l='B', protisdon=protisdon)


def characterize_complex(pdb_file: str, binding_site_id: str) -> PLInteraction:
    pdb_complex = PDBComplex()
    pdb_complex.load_pdb(pdb_file)
    for ligand in pdb_complex.ligands:
        if ':'.join([ligand.hetid, ligand.chain, str(ligand.position)]) == binding_site_id:
            pdb_complex.characterize_complex(ligand)
    return pdb_complex.interaction_sets[binding_site_id]


class WaterBridgeTest(unittest.TestCase):

    def test_3ems(self) -> None:
        interactions = characterize_complex(pdb_path('3ems.pdb'), 'ARG:A:131')
        water_bridges = interactions.water_bridges
        self.assertEqual(len(water_bridges), 4)

    def test_1hpx_flap_water(self) -> None:
        """The flap water of HIV-1 protease bridges the inhibitor to Ile50 of both chains."""
        interactions = characterize_complex(pdb_path('1hpx.pdb'), 'KNI:B:900')
        bridged_residues = {(wb.resnr, wb.reschain) for wb in interactions.water_bridges}
        self.assertTrue({(50, 'A'), (50, 'B')}.issubset(bridged_residues))


class WaterBridgeRefinementTest(unittest.TestCase):
    """Refinement of the water bridges of a single water with two acceptors and two donors."""

    def test_second_donor_is_kept(self) -> None:
        bridges = [water_bridge(acceptor=10, donor=20, w_angle=111.5, resnr=50),
                   water_bridge(acceptor=10, donor=21, w_angle=105.1, resnr=51),
                   water_bridge(acceptor=11, donor=20, w_angle=107.8, resnr=50),
                   water_bridge(acceptor=11, donor=21, w_angle=112.3, resnr=51)]
        refined = PLInteraction.refine_water_bridges(bridges, [], [])
        self.assertEqual({(10, 20), (11, 21)}, {(wb.a_orig_idx, wb.d_orig_idx) for wb in refined})

    def test_one_donor_still_bridges_twice(self) -> None:
        bridges = [water_bridge(acceptor=10, donor=20, w_angle=111.5, resnr=50),
                   water_bridge(acceptor=11, donor=20, w_angle=107.8, resnr=50),
                   water_bridge(acceptor=12, donor=20, w_angle=135.0, resnr=50)]
        refined = PLInteraction.refine_water_bridges(bridges, [], [])
        self.assertEqual({(10, 20), (11, 20)}, {(wb.a_orig_idx, wb.d_orig_idx) for wb in refined})

    def test_angles_closest_to_omega_win(self) -> None:
        bridges = [water_bridge(acceptor=10, donor=20, w_angle=135.0, resnr=50),
                   water_bridge(acceptor=11, donor=21, w_angle=108.0, resnr=51),
                   water_bridge(acceptor=12, donor=22, w_angle=112.0, resnr=52),
                   water_bridge(acceptor=13, donor=23, w_angle=75.0, resnr=53)]
        refined = PLInteraction.refine_water_bridges(bridges, [], [])
        self.assertEqual({11, 12}, {wb.a_orig_idx for wb in refined})

    def test_acceptor_keeps_its_best_donor(self) -> None:
        bridges = [water_bridge(acceptor=10, donor=20, w_angle=130.0, resnr=50),
                   water_bridge(acceptor=10, donor=21, w_angle=109.0, resnr=51)]
        refined = PLInteraction.refine_water_bridges(bridges, [], [])
        self.assertEqual([(10, 21)], [(wb.a_orig_idx, wb.d_orig_idx) for wb in refined])

    def test_protein_acceptors_each_bridge_once(self) -> None:
        """One ligand donor bridges to three protein acceptors."""
        bridges = [water_bridge(acceptor=10, donor=20, w_angle=135.0, resnr=50, protisdon=False),
                   water_bridge(acceptor=11, donor=20, w_angle=108.0, resnr=51, protisdon=False),
                   water_bridge(acceptor=12, donor=20, w_angle=112.0, resnr=52, protisdon=False)]
        refined = PLInteraction.refine_water_bridges(bridges, [], [])
        self.assertEqual({11, 12}, {wb.a_orig_idx for wb in refined})

    def test_protein_acceptor_keeps_its_best_ligand_donor(self) -> None:
        bridges = [water_bridge(acceptor=10, donor=20, w_angle=130.0, resnr=50, protisdon=False),
                   water_bridge(acceptor=10, donor=21, w_angle=109.0, resnr=50, protisdon=False)]
        refined = PLInteraction.refine_water_bridges(bridges, [], [])
        self.assertEqual([(10, 21)], [(wb.a_orig_idx, wb.d_orig_idx) for wb in refined])

    def test_ligand_donor_may_bridge_to_two_protein_acceptors(self) -> None:
        """With the protein as acceptor, only the acceptor atom has to be different."""
        bridges = [water_bridge(acceptor=10, donor=20, w_angle=111.0, resnr=50, protisdon=False),
                   water_bridge(acceptor=11, donor=20, w_angle=108.0, resnr=51, protisdon=False),
                   water_bridge(acceptor=12, donor=21, w_angle=113.0, resnr=52, protisdon=False)]
        refined = PLInteraction.refine_water_bridges(bridges, [], [])
        self.assertEqual({(10, 20), (11, 20)}, {(wb.a_orig_idx, wb.d_orig_idx) for wb in refined})
