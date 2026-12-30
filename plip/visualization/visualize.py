import math
from collections import defaultdict

from pymol import cmd

from plip.basic import config, logger
from plip.basic.remote import VisualizerData
from plip.basic.supplemental import start_pymol, select_region
from plip.visualization.pymol import PyMOLVisualizer

logger = logger.get_logger()


def _map_cif_atoms(input_atoms, pymol_atoms, tolerance=0.002):
    """Return PyMOL index -> Open Babel ID, requiring a bijective match."""
    if len(input_atoms) != len(pymol_atoms):
        raise ValueError(
            "CIF visualization atom counts differ: "
            f"Open Babel={len(input_atoms)}, PyMOL={len(pymol_atoms)}"
        )
    if not input_atoms:
        raise ValueError("CIF visualization has no input atoms")
    if tolerance <= 0:
        raise ValueError("Mapping tolerance must be positive")

    def cell(coords):
        if len(coords) != 3 or not all(math.isfinite(float(x)) for x in coords):
            raise ValueError("CIF visualization encountered invalid coordinates")
        return tuple(math.floor(float(x) / tolerance) for x in coords)

    buckets = defaultdict(list)
    pymol_indices = set()

    for atom in pymol_atoms:
        if atom.index in pymol_indices:
            raise ValueError("Duplicate PyMOL atom index")
        pymol_indices.add(atom.index)

        if getattr(atom, "alt", "").strip():
            raise ValueError(
                "CIF visualization does not support alternate locations"
            )
        symbol = str(atom.symbol).strip().upper()
        buckets[(symbol, cell(atom.coord))].append(atom)

    mapping = {}
    seen_ob_ids = set()

    for ob_id, symbol, coords in input_atoms:
        if ob_id in seen_ob_ids:
            raise ValueError(f"Duplicate Open Babel atom ID: {ob_id}")
        seen_ob_ids.add(ob_id)

        cx, cy, cz = cell(coords)
        candidates = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    key = (
                        str(symbol).strip().upper(),
                        (cx + dx, cy + dy, cz + dz),
                    )
                    for atom in buckets.get(key, ()):
                        if math.dist(coords, atom.coord) <= tolerance:
                            candidates.append(atom.index)

        if len(candidates) != 1:
            raise ValueError(
                f"Open Babel atom {ob_id} has {len(candidates)} PyMOL "
                "coordinate-and-element matches"
            )
        index = candidates[0]
        if index in mapping:
            raise ValueError(
                f"PyMOL atom index {index} matches multiple Open Babel atoms"
            )
        mapping[index] = ob_id

    if set(mapping) != pymol_indices:
        raise ValueError("CIF atom mapping does not cover the PyMOL object")
    return mapping


def _required_cif_ids(data):
    """Collect the input atom IDs used by the existing visualizer."""
    ids = set(data.cif_ligand_ids)
    ids.update(data.metal_ids)
    ids.update(data.unpaired_hba_idx)
    ids.update(data.unpaired_hbd_idx)
    ids.update(data.unpaired_hal_idx)

    hydrophobic = data.hydrophobic_contacts
    ids.update(hydrophobic.bs_ids)
    ids.update(hydrophobic.lig_ids)
    for pair in hydrophobic.pairs_ids:
        ids.update(pair)

    hbonds = data.hbonds
    for pair in hbonds.ldon_id + hbonds.pdon_id:
        ids.update(pair)
    for values in (
        hbonds.lig_don_id, hbonds.prot_acc_id,
        hbonds.prot_don_id, hbonds.lig_acc_id,
    ):
        ids.update(values)

    for bond in data.halogen_bonds:
        ids.update((bond.don_id, bond.acc_id))
    for stack in data.pistacking:
        ids.update(stack.proteinring_atoms)
        ids.update(stack.ligandring_atoms)
    for interaction in data.pication:
        ids.update(interaction.ring_atoms)
        ids.update(interaction.charge_atoms)
    for bridge in data.saltbridges:
        ids.update(bridge.positive_atoms)
        ids.update(bridge.negative_atoms)
    for bridge in data.waterbridges:
        ids.update((bridge.don_id, bridge.acc_id, bridge.water_id))
    for complex_ in data.metal_complexes:
        ids.update((complex_.metal_id, complex_.target_id))

    return ids


def _drop_coordinate_less_atoms(object_name):
    """Remove atoms that PyMOL's CIF reader created without state-1
    coordinates (placeholder CA atoms). cmd.alter visits them, but they have
    no counterpart in the Open Babel input. Done before the index mapping is
    built, because PyMOL renumbers `index` after a removal."""
    visible, allatoms = set(), []
    cmd.iterate_state(1, object_name, "visible.add(index)",
                      space={"visible": visible})
    cmd.iterate(object_name, "allatoms.append((index, name))",
                space={"allatoms": allatoms})
    extra = [(i, n) for i, n in allatoms if i not in visible]
    if not extra:
        return
    bad = sorted({n for _, n in extra if n.strip().upper() != "CA"})
    if bad:
        raise ValueError(
            f"PyMOL created {len(extra)} atoms without coordinates, "
            f"including non-CA names {bad[:5]}; refusing to remove them"
        )
    logger.debug(f"removing {len(extra)} coordinate-less CA atoms "
                 "added by PyMOL's CIF reader")
    cmd.alter(object_name, "q = q if index in visible else -1.0",
              space={"visible": visible})
    cmd.remove(f"({object_name}) and q < 0")


def _load_direct_cif(data, object_name):
    """Load, validate and assign Open Babel IDs within a PyMOL object."""
    cmd.load(data.source_cif_path, object_name)

    if object_name not in cmd.get_names("objects"):
        raise ValueError(
            f"PyMOL did not create object {object_name!r} from "
            f"{data.source_cif_path!r}; objects present: "
            f"{cmd.get_names('objects')!r}"
        )

    if cmd.count_states(object_name) != 1:
        raise ValueError(
            "CIF visualization requires exactly one PyMOL state"
        )

    _drop_coordinate_less_atoms(object_name)
    atoms = cmd.get_model(object_name, state=1).atom
    mapping = _map_cif_atoms(data.cif_input_atoms, atoms)

    missing = _required_cif_ids(data).difference(mapping.values())
    if missing:
        raise ValueError(
            "CIF visualization has interaction or ligand atom IDs absent "
            f"from the input mapping: {sorted(missing)[:10]}"
        )
    if not data.cif_ligand_ids:
        raise ValueError("CIF visualization has no ligand atom IDs")

    # PyMOL's index is used only to perform this assignment. PLIP's existing
    # drawing code can then continue selecting the atoms by Open Babel ID.
    cmd.alter(
        object_name,
        "ID = id_by_index[index]",
        space={"id_by_index": mapping},
    )

    # Fail rather than draw if PyMOL did not retain the expected IDs.
    assigned = {
        atom.index: atom.id
        for atom in cmd.get_model(object_name, state=1).atom
    }
    if assigned != mapping:
        raise ValueError("PyMOL did not retain the assigned Open Babel IDs")

def visualize_in_pymol(plcomplex) -> None:
    """Visualizes the given Protein-Ligand complex at one site in PyMOL."""

    vis = PyMOLVisualizer(plcomplex)

    #####################
    # Set everything up #
    #####################

    pdbid = plcomplex.pdbid
    if plcomplex.is_direct_cif:
        # Avoid PyMOL selection keywords such as "model".
        pdbid = "plip_cif_" + pdbid
        vis.protname = pdbid
#    lig_members = plcomplex.lig_members
#    pdbid = plcomplex.pdbid
    lig_members = plcomplex.lig_members
    chain = plcomplex.chain
    if config.PEPTIDES or config.CHAINS:
        vis.ligname = 'PeptideChain%s' % plcomplex.chain
    if config.REGIONS:
        lig_idx = config.REGIONS.index(plcomplex.regions)
        vis.ligname = f'Ligand{lig_idx+1}'
    if config.INTRA is not None:
        vis.ligname = 'Intra%s' % plcomplex.chain

    ligname = vis.ligname
    hetid = plcomplex.hetid

    metal_ids = plcomplex.metal_ids
    metal_ids_str = '+'.join([str(i) for i in metal_ids])

    ########################
    # Basic visualizations #
    ########################

    # Do not add -p, PyMOL would read and run commands from the standard input of PLIP
    start_pymol(run=True, options='-cq', quiet=not config.VERBOSE and not config.SILENT)

    if plcomplex.is_direct_cif:
        # Each generated CIF session must start without objects from a
        # previously visualized binding site.
        cmd.reinitialize()
        vis.set_initial_representations()
        _load_direct_cif(plcomplex, pdbid)
        cmd.frame(1)
    else:
        vis.set_initial_representations()
        cmd.read_pdbstr(plcomplex.source_pdb_file_content, f"{pdbid}_orig")
        cmd.frame(config.MODEL)
        current_name = cmd.get_object_list(selection='(all)')[0]
        logger.debug(f'setting current_name to {current_name} and PDB-ID to {pdbid}')
        cmd.set_name(current_name, pdbid)
    cmd.hide('everything', 'all')
    if plcomplex.is_direct_cif:
        vis.select_by_ids(
            ligname, plcomplex.cif_ligand_ids, restrict=pdbid
        )
        if cmd.count_atoms(ligname) != len(set(plcomplex.cif_ligand_ids)):
            raise ValueError("PyMOL ligand selection did not match all ligand IDs")
    elif config.PEPTIDES:
        cmd.select(ligname, 'chain %s and not resn HOH' % plcomplex.chain)
    elif config.REGIONS:
        lig_region, rec_region = plcomplex.regions
        lig_selection = select_region(lig_region)
        cmd.select(ligname, lig_selection)
    else:
        cmd.select(ligname, 'resn %s and chain %s and resi %s*' % (hetid, chain, plcomplex.position))
    logger.debug(f'selecting ligand for PDBID {pdbid} and ligand name {ligname}')
    logger.debug(f'resn {hetid} and chain {chain} and resi {plcomplex.position}')

    # Visualize and color metal ions if there are any
    if not len(metal_ids) == 0:
        vis.select_by_ids(ligname, metal_ids, selection_exists=True)
        cmd.show('spheres', 'id %s and %s' % (metal_ids_str, pdbid))

    # Additionally, select all members of composite ligands
    if len(lig_members) > 1 and not plcomplex.is_direct_cif:
        for member in lig_members:
            resid, chain, resnr = member[0], member[1], str(member[2])
            cmd.select(ligname, '%s or (resn %s and chain %s and resi %s)' % (ligname, resid, chain, resnr))

    cmd.show('sticks', ligname)
    cmd.color('myblue')
    cmd.color('myorange', ligname)
    cmd.util.cnc('all')
    if not len(metal_ids) == 0:
        cmd.color('hotpink', 'id %s' % metal_ids_str)
        cmd.hide('sticks', 'id %s' % metal_ids_str)
        cmd.set('sphere_scale', 0.3, ligname)
    cmd.deselect()

    vis.make_initial_selections()

    vis.show_hydrophobic()  # Hydrophobic Contacts
    vis.show_hbonds()  # Hydrogen Bonds
    vis.show_halogen()  # Halogen Bonds
    vis.show_stacking()  # pi-Stacking Interactions
    vis.show_cationpi()  # pi-Cation Interactions
    vis.show_sbridges()  # Salt Bridges
    vis.show_wbridges()  # Water Bridges
    vis.show_metal()  # Metal Coordination

    vis.refinements()

    vis.zoom_to_ligand()

    vis.selections_cleanup()

    vis.selections_group()
    vis.additional_cleanup()
    if config.DNARECEPTOR:
        # Rename Cartoon selection to Line selection and change repr.
        cmd.set_name('%sCartoon' % plcomplex.pdbid, '%sLines' % plcomplex.pdbid)
        cmd.hide('cartoon', '%sLines' % plcomplex.pdbid)
        cmd.show('lines', '%sLines' % plcomplex.pdbid)

    if config.PEPTIDES or config.CHAINS:
        filename = "%s_PeptideChain%s" % (pdbid.upper(), plcomplex.chain)
        if config.PYMOL:
            vis.save_session(config.OUTPATH, override=filename)
    elif config.REGIONS:
        filename = f"{pdbid.upper()}_ProteinRegion_{vis.ligname}"
        if config.PYMOL:
            vis.save_session(config.OUTPATH, override=filename)
    elif config.INTRA is not None:
        filename = "%s_IntraChain%s" % (pdbid.upper(), plcomplex.chain)
        if config.PYMOL:
            vis.save_session(config.OUTPATH, override=filename)
    else:
        filename = '%s_%s' % (pdbid.upper(), "_".join([hetid, plcomplex.chain, plcomplex.position]))
        if config.PYMOL:
            vis.save_session(config.OUTPATH)
    if config.PICS:
        vis.save_picture(config.OUTPATH, filename)
