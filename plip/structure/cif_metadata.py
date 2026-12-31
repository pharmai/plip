"""Read-only mmCIF metadata and validation layer (experimental).

Reports what the CIF says and where it disagrees with Open Babel.
It does NOT repair anything and does NOT validate bond orders,
protonation, aromaticity or interactions.
"""
from __future__ import annotations

import math
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from typing import Mapping, Sequence

import gemmi
from gemmi import cif

COORD_TOL = 0.002  # matches the existing comparison harness
NUCLEOTIDE_NAMES = frozenset(
    "DA DC DG DT DU DI A C G T U I".split())
IDENTITY_SYMMETRY = (None, "1_555")
STANDARD_AMINO_ACIDS = frozenset((
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER "
    "THR TRP TYR VAL").split())


class UnsupportedCifError(ValueError):
    def __init__(self, issues):
        self.issues = tuple(issues)
        shown = "; ".join(f"{i.code}: {i.message}" for i in self.issues[:5])
        more = f" (+{len(self.issues) - 5} more)" if len(self.issues) > 5 else ""
        super().__init__(shown + more)


@dataclass(frozen=True)
class Issue:
    severity: str  # "error" | "warning" | "info"
    code: str
    message: str
    ref: object = None


@dataclass(frozen=True)
class SupportPolicy:
    allow_multiple_models: bool = False
    allow_altlocs: bool = False
    allow_insertion_codes: bool = False


STRICT_V1 = SupportPolicy()

CIF_BOND_ORDER_NOTE = (
    "Bond orders are perceived by Open Babel from geometry, because the "
    "mmCIF coordinate table contains no bond information. For ligands with "
    "chemically equivalent atoms (for example amidinium, guanidinium, "
    "carboxylate, sulfate and phosphate groups), the assignment of donor "
    "and acceptor roles can differ from the PDB route, which reads the "
    "deposited connectivity. Polar-contact counts for such ligands should "
    "be treated as approximate."
)


@dataclass(frozen=True)
class CifAtom:
    row: int                    # 0-based index in the whole _atom_site loop
    atom_site_id: str
    model: int
    group: str
    type_symbol: str            # raw token
    atomic_num: int             # 0 = Gemmi could not resolve it
    label_atom: str
    label_alt: str | None
    label_comp: str
    label_asym: str
    label_seq: int | None
    auth_atom: str
    auth_comp: str
    auth_asym: str
    auth_seq: int | None
    ins_code: str | None
    xyz: tuple[float, float, float]


@dataclass(frozen=True)
class CifAtomRef:
    label_asym: str | None
    label_comp: str | None
    label_seq: int | None
    label_atom: str | None
    alt: str | None
    ins_code: str | None
    auth_asym: str | None
    auth_comp: str | None
    auth_seq: int | None
    symmetry: str | None


@dataclass(frozen=True)
class CifLink:
    conn_id: str
    conn_type: str
    kind: str                   # "covalent" | "metal_coordination" | "other"
    ptnr1: CifAtomRef
    ptnr2: CifAtomRef
    distance: float | None


@dataclass(frozen=True)
class CifModres:
    label_comp: str | None
    auth_comp: str | None
    auth_asym: str | None
    auth_seq: int | None
    ins_code: str | None
    parent_comp: str | None


@dataclass(frozen=True)
class CifMetadata:
    path: str
    models: tuple[int, ...]
    selected_model: int
    atoms: tuple[CifAtom, ...]          # selected model only
    links: tuple[CifLink, ...]
    modres: tuple[CifModres, ...]
    altlocs: Mapping[str, tuple[CifAtom, ...]]
    issues: tuple[Issue, ...]


@dataclass(frozen=True)
class ObAtomView:
    idx: int
    atomic_num: int
    resname: str
    atom_name: str
    chain: str
    resnum: int
    xyz: tuple[float, float, float]


@dataclass(frozen=True)
class AtomMapping:
    matched: Mapping[int, int]          # CifAtom.row -> OB idx
    unmatched_cif: tuple[int, ...]
    unmatched_ob: tuple[int, ...]
    ambiguous: Mapping[int, tuple[int, ...]]
    ob_identifier_basis: Mapping[str, Mapping[str, int]]
    issues: tuple[Issue, ...]
    used_row_order: bool


# ---------------------------------------------------------------- reading
def _column(block, tag):
    col = block.find_values(tag)
    if len(col) == 0:
        return None
    return [None if v in ("?", ".") else cif.as_string(v) for v in col]


def _int(value, what):
    if value is None:
        return None
    try:
        return int(value)
    except ValueError as exc:
        raise ValueError(f"non-integer {what}: {value!r}") from exc


def _element_number(symbol):
    try:
        return int(gemmi.Element(symbol).atomic_number)
    except (RuntimeError, ValueError, TypeError):
        return 0


def _is_metal(atomic_num):
    try:
        return bool(gemmi.Element(atomic_num).is_metal)
    except (RuntimeError, ValueError, TypeError, AttributeError):
        return False


_ATOM_FIELDS = (
    "group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id",
    "label_comp_id", "label_asym_id", "label_seq_id", "pdbx_PDB_ins_code",
    "Cartn_x", "Cartn_y", "Cartn_z", "auth_seq_id", "auth_comp_id",
    "auth_asym_id", "auth_atom_id", "pdbx_PDB_model_num",
)
_ATOM_REQUIRED = (
    "id", "type_symbol", "label_atom_id", "label_comp_id", "label_asym_id",
    "Cartn_x", "Cartn_y", "Cartn_z",
)


def _read_atoms(block, issues):
    cols = {f: _column(block, "_atom_site." + f) for f in _ATOM_FIELDS}
    if cols["id"] is None:
        raise ValueError("no _atom_site.id column (empty or missing _atom_site)")
    n = len(cols["id"])
    for f in _ATOM_REQUIRED:
        if cols[f] is None or len(cols[f]) != n:
            raise ValueError(f"_atom_site.{f} missing or wrong length")
    absent = [f for f in ("auth_asym_id", "auth_comp_id", "auth_seq_id",
                          "auth_atom_id") if cols[f] is None]
    if absent:
        issues.append(Issue(
            "warning", "AUTH_IDS_ABSENT",
            f"_atom_site columns {absent} absent; label_* values used instead"))

    def val(field, i):
        col = cols[field]
        return None if col is None else col[i]

    atoms = []
    for i in range(n):
        label_atom, label_comp = val("label_atom_id", i), val("label_comp_id", i)
        label_asym = val("label_asym_id", i)
        label_seq = _int(val("label_seq_id", i), "label_seq_id")
        if None in (label_atom, label_comp, label_asym):
            raise ValueError(f"_atom_site row {i}: null required identifier")
        try:
            xyz = tuple(float(val(f, i)) for f in ("Cartn_x", "Cartn_y", "Cartn_z"))
        except (TypeError, ValueError) as exc:
            raise ValueError(f"_atom_site row {i}: bad coordinates") from exc
        raw_symbol = val("type_symbol", i) or ""
        atoms.append(CifAtom(
            row=i,
            atom_site_id=val("id", i),
            model=_int(val("pdbx_PDB_model_num", i) or "1", "model number"),
            group=val("group_PDB", i) or "",
            type_symbol=raw_symbol,
            atomic_num=_element_number(raw_symbol),
            label_atom=label_atom,
            label_alt=val("label_alt_id", i),
            label_comp=label_comp,
            label_asym=label_asym,
            label_seq=label_seq,
            auth_atom=val("auth_atom_id", i) or label_atom,
            auth_comp=val("auth_comp_id", i) or label_comp,
            auth_asym=val("auth_asym_id", i) or label_asym,
            auth_seq=(_int(val("auth_seq_id", i), "auth_seq_id")
                      if cols["auth_seq_id"] is not None else label_seq),
            ins_code=val("pdbx_PDB_ins_code", i),
            xyz=xyz,
        ))
    return atoms


def _classify(conn_type):
    t = conn_type.lower()
    if t.startswith(("covale", "disulf")):
        return "covalent"
    if t.startswith("metalc"):
        return "metal_coordination"
    return "other"


def _read_links(block):
    def col(name):
        return _column(block, "_struct_conn." + name)

    ids, types = col("id"), col("conn_type_id")
    if ids is None or types is None:
        return []

    def ref_cols(p):
        names = {
            "label_asym": f"{p}_label_asym_id", "label_comp": f"{p}_label_comp_id",
            "label_seq": f"{p}_label_seq_id", "label_atom": f"{p}_label_atom_id",
            "alt": f"pdbx_{p}_label_alt_id", "ins": f"pdbx_{p}_PDB_ins_code",
            "auth_asym": f"{p}_auth_asym_id", "auth_comp": f"{p}_auth_comp_id",
            "auth_seq": f"{p}_auth_seq_id", "symmetry": f"{p}_symmetry",
        }
        return {k: col(v) for k, v in names.items()}

    c1, c2, dist = ref_cols("ptnr1"), ref_cols("ptnr2"), col("pdbx_dist_value")

    def ref(c, i):
        g = lambda k: None if c[k] is None else c[k][i]
        return CifAtomRef(
            g("label_asym"), g("label_comp"), _int(g("label_seq"), "link seq"),
            g("label_atom"), g("alt"), g("ins"), g("auth_asym"), g("auth_comp"),
            _int(g("auth_seq"), "link auth seq"), g("symmetry"))

    return [
        CifLink(ids[i], types[i] or "", _classify(types[i] or ""),
                ref(c1, i), ref(c2, i),
                float(dist[i]) if dist and dist[i] else None)
        for i in range(len(ids))
    ]


def _read_modres(block):
    def col(name):
        return _column(block, "_pdbx_struct_mod_residue." + name)

    comps = col("label_comp_id")
    if comps is None:
        return []
    auth_comp, asym, seq = col("auth_comp_id"), col("auth_asym_id"), col("auth_seq_id")
    ins, parent = col("PDB_ins_code"), col("parent_comp_id")
    pick = lambda c, i: None if c is None else c[i]
    return [CifModres(comps[i], pick(auth_comp, i), pick(asym, i),
                      _int(pick(seq, i), "modres seq"), pick(ins, i),
                      pick(parent, i)) for i in range(len(comps))]


def read_cif_metadata(path, model: int = 1) -> CifMetadata:
    try:
        block = cif.read(str(path)).sole_block()
    except (RuntimeError, ValueError, OSError) as exc:
        raise ValueError(f"cannot read mmCIF {path}: {exc}") from exc

    issues: list[Issue] = []
    all_atoms = _read_atoms(block, issues)
    models = tuple(sorted({a.model for a in all_atoms}))
    if model not in models:
        raise ValueError(f"model {model} not in file (models: {models})")
    atoms = tuple(a for a in all_atoms if a.model == model)

    for a in atoms:
        if a.atomic_num == 0:
            issues.append(Issue(
                "error", "CIF_ELEMENT_UNRECOGNIZED",
                f"row {a.row} id {a.atom_site_id}: type_symbol "
                f"{a.type_symbol!r} not recognised by Gemmi", a))

    altlocs = defaultdict(list)
    for a in atoms:
        if a.label_alt:
            altlocs[a.label_alt].append(a)

    return CifMetadata(
        str(path), models, model, atoms, tuple(_read_links(block)),
        tuple(_read_modres(block)),
        {k: tuple(v) for k, v in altlocs.items()}, tuple(issues))


# ------------------------------------------------------------ policy checks
def _atom_index(atoms):
    index = defaultdict(list)
    for a in atoms:
        index[(a.auth_asym, a.auth_seq, a.ins_code or "", a.label_comp,
               a.label_atom)].append(a)
    return index


def _resolve(ref, index):
    key = (ref.auth_asym or ref.label_asym, ref.auth_seq, ref.ins_code or "",
           ref.label_comp, ref.label_atom)
    hits = index.get(key, [])
    if ref.alt:
        named = [a for a in hits if a.label_alt == ref.alt]
        # normalize_cif keeps one conformer per residue and clears its alt id,
        # but it only rewrites loop-form _struct_conn. A single-row (key-value)
        # _struct_conn still names the old conformer, so fall back to the
        # atoms without an altloc.
        hits = named or [a for a in hits if a.label_alt is None]
    return hits


def expected_ob_chains(meta: CifMetadata) -> dict[str, str]:
    """label_asym_id -> chain letter Open Babel's mcif reader should assign.

    mmcifformat.cpp numbers each new label_asym_id in order of first
    appearance and OBResidue::SetChainNum stores 'A' + n - 1. The label text
    itself is never used. Beyond 26 asyms the result is not a letter.
    """
    order = {}
    for a in meta.atoms:
        if a.label_asym not in order:
            order[a.label_asym] = len(order) + 1
    return {k: chr(ord("A") + n - 1) for k, n in order.items()}


def check_supported(meta: CifMetadata, policy: SupportPolicy = STRICT_V1):
    out = list(meta.issues)

    def add(sev, code, msg, ref=None):
        out.append(Issue(sev, code, msg, ref))

    sev = lambda allowed: "warning" if allowed else "error"

    if len(meta.models) > 1:
        add(sev(policy.allow_multiple_models), "MULTIPLE_MODELS",
            f"models {meta.models}; Open Babel's mcif model handling is unverified")
    if meta.altlocs:
        add(sev(policy.allow_altlocs), "ALTLOC_PRESENT",
            f"altlocs {sorted(meta.altlocs)}; direct-CIF path sets altconf=[]")
    ins = sorted({a.ins_code for a in meta.atoms if a.ins_code})
    if ins:
        add(sev(policy.allow_insertion_codes), "INSERTION_CODE_PRESENT",
            f"insertion codes {ins}; PLIP identity is (chain, number)")
    multi = sorted({a.auth_asym for a in meta.atoms if len(a.auth_asym) != 1})
    if multi:
        add("error", "CHAIN_ID_MULTICHAR", f"multi-character chain ids {multi}")

    # Open Babel's mcif reader was observed to use label_* identifiers for
    # polymer residues (and label_asym_id for hetero chains) in three
    # fixtures. Flag entries where label and author identifiers differ.
    poly = [a for a in meta.atoms if a.label_seq is not None]
    if any(a.label_asym != a.auth_asym for a in poly):
        add("warning", "POLYMER_CHAIN_ID_DIVERGES",
            "polymer label_asym_id differs from auth_asym_id; Open Babel "
            "chain IDs may not match author chain IDs")
    if any(a.label_seq != a.auth_seq for a in poly):
        add("warning", "POLYMER_NUMBERING_DIVERGES",
            "polymer label_seq_id differs from auth_seq_id; Open Babel "
            "residue numbers followed label numbering in tested fixtures")
    if any(a.label_seq is None and a.label_asym != a.auth_asym
           for a in meta.atoms):
        add("info", "HETERO_CHAIN_ID_DIVERGES",
            "hetero/water label_asym_id differs from auth_asym_id")

    ob_chains = expected_ob_chains(meta)
    if len(ob_chains) > 26:
        add("error", "OB_CHAIN_ORDINAL_OVERFLOW",
            f"{len(ob_chains)} label asyms; Open Babel chain letters are "
            "ordinals and run past 'Z'")
    moved = {k: v for k, v in ob_chains.items() if k != v}
    if moved:
        add("warning", "OB_CHAIN_ORDINAL_DIFFERS",
            "Open Babel chain letters follow first appearance of "
            f"label_asym_id, not its text; label -> Open Babel: {moved}")
    het_std = sorted({a.label_comp for a in meta.atoms
                      if a.group == "HETATM"
                      and a.label_comp in STANDARD_AMINO_ACIDS})
    if het_std:
        add("warning", "HETATM_STANDARD_RESIDUE",
            f"HETATM rows named {het_std}; Open Babel's mcif reader ignores "
            "group_PDB, so PLIP will treat them as receptor residues")

    # Open Babel's GetResidueNumber needs a name longer than 2 characters;
    # shorter label_comp_id values (DA, DC, ZN, CA ...) get the UNK key.
    short = sorted({a.label_comp for a in meta.atoms
                    if len(a.label_comp) < 3})
    short_nuc = [n for n in short if n.upper() in NUCLEOTIDE_NAMES]
    short_other = [n for n in short if n.upper() not in NUCLEOTIDE_NAMES]
    if short_nuc:
        add("warning", "OB_RESIDUE_NAME_UNRECOGNIZED",
            f"nucleotide names {short_nuc} are shorter than 3 characters; "
            "Open Babel gives them the UNK key, so they are not recognised "
            "as nucleic acid and are ligand candidates in default mode")
    if short_other:
        add("info", "OB_RESIDUE_NAME_UNRECOGNIZED",
            f"residue names {short_other} are shorter than 3 characters; "
            "Open Babel gives them the UNK key")

    residues = defaultdict(set)
    for a in meta.atoms:
        residues[(a.auth_asym, a.auth_seq, a.ins_code)].add(
            (a.label_comp, a.label_asym))
    for key, ids in residues.items():
        if len(ids) > 1:
            add("error", "RESIDUE_KEY_COLLISION",
                f"author residue {key} maps to {sorted(ids)}")

    if meta.modres:
        add("warning", "MODRES_PRESENT",
            f"{len(meta.modres)} modified residue(s) declared; direct-CIF "
            "loading excludes them as ligands but does not otherwise "
            "interpret them")

    index = _atom_index(meta.atoms)
    for link in meta.links:
        found = []
        for ref in (link.ptnr1, link.ptnr2):
            hits = _resolve(ref, index)
            if len(hits) != 1:
                add("error", "LINK_UNRESOLVED",
                    f"{link.conn_id}: {len(hits)} atoms match "
                    f"{ref.auth_asym}/{ref.label_comp}/{ref.auth_seq}/"
                    f"{ref.label_atom}", link)
            found.append(hits[0] if len(hits) == 1 else None)

        if (link.ptnr1.symmetry not in IDENTITY_SYMMETRY
                or link.ptnr2.symmetry not in IDENTITY_SYMMETRY):
            add("warning", "LINK_SYMMETRY",
                f"{link.conn_id} ({link.conn_type}) involves a symmetry mate "
                f"({link.ptnr1.symmetry}, {link.ptnr2.symmetry}); partner is "
                "not in the coordinate set PLIP sees", link)

        if link.kind == "metal_coordination":
            add("info", "LINK_METAL", f"{link.conn_id}: metal coordination", link)
        elif link.kind == "covalent":
            comps = {link.ptnr1.label_comp, link.ptnr2.label_comp}
            if comps - STANDARD_AMINO_ACIDS - {
                    m.label_comp for m in meta.modres}:
                add("warning", "LINK_COVALENT_LIGAND",
                    f"{link.conn_id}: covalent link touches {sorted(comps)}; "
                    "ligand-ligand links merge the ligands into one composite "
                    "ligand, as LINK records do on the PDB route", link)

        if all(found):
            metal = [_is_metal(a.atomic_num) for a in found]
            if link.kind == "covalent" and any(metal):
                add("warning", "LINK_KIND_ELEMENT_MISMATCH",
                    f"{link.conn_id}: covalent link to a metal", link)
            if link.kind == "metal_coordination" and not any(metal):
                add("warning", "LINK_KIND_ELEMENT_MISMATCH",
                    f"{link.conn_id}: metalc link without a metal", link)
    return out


from dataclasses import dataclass as _dataclass


@_dataclass(frozen=True)
class NormalizePolicy:
    """Opt-in rewrites applied to a COPY of the CIF before Open Babel reads it."""
    fix_element_case: bool = False   # ZN -> Zn (Open Babel's lookup is case-sensitive)
    resolve_altlocs: bool = False    # keep highest-occupancy conformer per residue
    strip_hydrogens: bool = False    # drop H/D rows (PLIP re-adds polar H)
    relabel_author_ids: bool = False  # label_asym/seq := auth_asym/seq
    renumber_insertions: bool = False  # give insertion-code residues unique numbers


NORMALIZE_ALL = NormalizePolicy(True, True)


@_dataclass
class NormalizeReport:
    rows_in: int = 0
    rows_out: int = 0
    element_changes: dict = None     # {"ZN->Zn": count}
    altloc_rows_dropped: int = 0
    altloc_residues: int = 0
    hydrogens_removed: int = 0
    link_conformers_preferred: int = 0
    links_alt_cleared: int = 0
    links_dropped: int = 0
    chain_relabel: dict = None       # author chain -> OB letter
    rows_relabeled: int = 0
    insertions_renumbered: int = 0
    insertion_map: dict = None       # 'A:52A' -> '301'
    links_renumbered: int = 0
    struct_conn_looped: bool = False  # single-row _struct_conn made a loop

    def summary(self) -> str:
        base = self._base_summary()
        out = base + f"; {self.hydrogens_removed} hydrogen rows removed"
        if self.struct_conn_looped:
            out += "; single-row _struct_conn converted to a loop"
        if self.chain_relabel is not None:
            out += (f"; author-ID relabel: {self.rows_relabeled} rows "
                    "changed, author chain -> Open Babel letter "
                    f"{self.chain_relabel}")
            if self.insertions_renumbered:
                out += (f"; {self.insertions_renumbered} insertion-code "
                        "residues renumbered above the chain maximum, "
                        f"{self.links_renumbered} link entries updated")
                if self.insertion_map:
                    items = list(self.insertion_map.items())
                    shown = ", ".join(f"{k}->{v}" for k, v in items[:50])
                    more = (f", +{len(items) - 50} more"
                            if len(items) > 50 else "")
                    out += f" (author -> analysed: {shown}{more})"
        return out

    def _base_summary(self) -> str:
        return (f"normalized mmCIF copy: {self.rows_in} -> {self.rows_out} "
                f"atom rows; element case fixed {self.element_changes or {}}; "
                f"altlocs resolved in {self.altloc_residues} residues "
                f"({self.altloc_rows_dropped} rows dropped, highest "
                "summed occupancy kept; "
                f"{self.link_conformers_preferred} linked conformers "
                f"preferred, {self.links_alt_cleared} link alt ids "
                f"cleared, {self.links_dropped} links to dropped "
                "conformers removed)")


def _pairs_to_loop(block, category):
    """Rewrite a key-value (single-row) category as a one-row loop.

    Call BEFORE taking any Loop handle: this changes the block's items.
    Returns True if the category was converted.
    """
    prefix = category.lower()
    tags, values = [], []
    for item in block:
        pair = item.pair
        if pair is not None and pair[0].lower().startswith(prefix):
            tags.append(pair[0])
            values.append(pair[1])
    if not tags:
        return False
    block.find_mmcif_category(category).erase()
    if any(block.find_pair(t) is not None for t in tags):
        raise ValueError(f"could not remove key-value {category} category")
    new_loop = block.init_loop(category, [t[len(category):] for t in tags])
    new_loop.add_row(values)
    return True


def normalize_cif(src, dst, policy: NormalizePolicy = NORMALIZE_ALL):
    """Write a normalized copy of `src` to `dst`; never touches `src`.

    Only _atom_site is edited. Returns a NormalizeReport. Callers must log
    report.summary() and should run validate_direct_cif on `dst`.
    """
    import re
    from collections import Counter
    import gemmi

    doc = gemmi.cif.read(str(src))
    block = doc.sole_block()
    struct_conn_looped = _pairs_to_loop(block, "_struct_conn.")
    loop = block.find_loop("_atom_site.id").get_loop()
    if loop is None:
        raise ValueError("no _atom_site loop")
    tags = [t.lower() for t in loop.tags]
    n, w = loop.length(), loop.width()
    flat = list(loop.values)          # row-major raw tokens
    cols = [flat[c::w] for c in range(w)]

    def col(name):
        return tags.index(name) if name in tags else None

    report = NormalizeReport(rows_in=n, rows_out=n, element_changes={})
    report.struct_conn_looped = struct_conn_looped
    dirty = False
    quotes = chr(34) + chr(39)

    ts = col("_atom_site.type_symbol")
    if policy.fix_element_case and ts is not None:
        changed = Counter()
        for r in range(n):
            raw = cols[ts][r]
            m = re.match(r"^([A-Za-z]{1,2})(.*)$", raw.strip(quotes))
            if not m:
                continue
            sym = m.group(1).capitalize()
            if gemmi.Element(sym).atomic_number == 0:
                continue
            new = sym + m.group(2)
            if new != raw:
                changed[f"{raw}->{new}"] += 1
                cols[ts][r] = new
                dirty = True
        report.element_changes = dict(changed)

    if policy.strip_hydrogens and ts is not None:
        keep_h = [r for r in range(n)
                  if cols[ts][r].strip(quotes).upper() not in ("H", "D")]
        if len(keep_h) != n:
            report.hydrogens_removed = n - len(keep_h)
            cols = [[c[r] for r in keep_h] for c in cols]
            n = len(keep_h)
            report.rows_out = n
            dirty = True

    alt = col("_atom_site.label_alt_id")
    if policy.resolve_altlocs and alt is not None:
        occ = col("_atom_site.occupancy")
        key_tags = ("_atom_site.pdbx_pdb_model_num", "_atom_site.label_asym_id",
                    "_atom_site.label_seq_id", "_atom_site.auth_seq_id",
                    "_atom_site.pdbx_pdb_ins_code")
        key_cols = [cols[i] for i in map(col, key_tags) if i is not None]

        def key(r):
            return tuple(c[r] for c in key_cols)

        ca = col("_atom_site.label_asym_id")
        cs = col("_atom_site.label_seq_id")
        cu = col("_atom_site.auth_seq_id")
        have_ids = None not in (ca, cs, cu)

        def link_key(asym, seq, authseq):
            if seq not in (".", "?"):
                return (asym, seq)
            return (asym, "auth:" + authseq)

        lloop, lcols, side_idx, linked = None, None, [], {}
        try:
            lloop = block.find_loop("_struct_conn.id").get_loop()
        except Exception:  # no loop-form _struct_conn
            lloop = None
        if lloop is not None:
            ltags = [t.lower() for t in lloop.tags]
            lw = len(ltags)
            lflat = list(lloop.values)
            lcols = [lflat[c::lw] for c in range(lw)]
            for side in ("1", "2"):
                names = (f"_struct_conn.ptnr{side}_label_asym_id",
                         f"_struct_conn.ptnr{side}_label_seq_id",
                         f"_struct_conn.ptnr{side}_auth_seq_id",
                         f"_struct_conn.pdbx_ptnr{side}_label_alt_id")
                if all(nm in ltags for nm in names):
                    side_idx.append([ltags.index(nm) for nm in names])
            for ia, isq, iau, ial in side_idx:
                for row in range(len(lcols[0])):
                    la = lcols[ial][row]
                    if la not in (".", "?"):
                        linked.setdefault(link_key(
                            lcols[ia][row], lcols[isq][row],
                            lcols[iau][row]), set()).add(la)

        rep = {}
        score = {}
        for r in range(n):
            a = cols[alt][r]
            if a in (".", "?"):
                continue
            try:
                o = float(cols[occ][r]) if occ is not None else 1.0
            except ValueError:
                o = 1.0
            score[(key(r), a)] = score.get((key(r), a), 0.0) + o
            rep[(key(r), a)] = r
        if linked and have_ids:
            for (k, a), r in rep.items():
                la = linked.get(link_key(cols[ca][r], cols[cs][r], cols[cu][r]))
                if la and len(la) == 1 and a in la:
                    score[(k, a)] += 1000.0
                    report.link_conformers_preferred += 1
        best = {}
        for (k, a), s in sorted(score.items(),
                                key=lambda kv: (-kv[1], kv[0][1])):
            best.setdefault(k, a)
        keep = []
        for r in range(n):
            a = cols[alt][r]
            if a in (".", "?"):
                keep.append(r)
            elif best[key(r)] == a:
                keep.append(r)
                cols[alt][r] = "."
        if linked and have_ids:
            kept = {}
            for (k, a), r in rep.items():
                if best.get(k) == a:
                    kept[link_key(cols[ca][r], cols[cs][r], cols[cu][r])] = a
            ldirty = False
            drop = set()
            for ia, isq, iau, ial in side_idx:
                for row in range(len(lcols[0])):
                    la = lcols[ial][row]
                    if la in (".", "?"):
                        continue
                    kk = link_key(lcols[ia][row], lcols[isq][row],
                                  lcols[iau][row])
                    if kept.get(kk) == la:
                        lcols[ial][row] = "?"
                        report.links_alt_cleared += 1
                        ldirty = True
                    elif kk in kept:
                        drop.add(row)   # names a conformer that was dropped
            if drop:
                lcols = [[v for r, v in enumerate(c) if r not in drop]
                         for c in lcols]
                report.links_dropped = len(drop)
                ldirty = True
            if ldirty:
                lloop.set_all_values(lcols)
        report.altloc_residues = len(best)
        report.altloc_rows_dropped = n - len(keep)
        if best:
            dirty = True
        if len(keep) != n:
            cols = [[c[r] for r in keep] for c in cols]
            report.rows_out = len(keep)

    if policy.relabel_author_ids:
        la = col("_atom_site.label_asym_id")
        ls = col("_atom_site.label_seq_id")
        aa = col("_atom_site.auth_asym_id")
        asq = col("_atom_site.auth_seq_id")
        if None in (la, ls, aa, asq):
            raise ValueError("relabel_author_ids needs label/auth asym and "
                             "seq columns in _atom_site")
        order = {}
        changed = 0
        for r in range(len(cols[0])):
            a_asym, a_seq = cols[aa][r], cols[asq][r]
            if a_asym in (".", "?") or a_seq in (".", "?"):
                raise ValueError(f"row {r}: missing author identifier; "
                                 "cannot relabel")
            order.setdefault(a_asym, len(order))
            if cols[la][r] != a_asym or cols[ls][r] != a_seq:
                changed += 1
            cols[la][r] = a_asym
            cols[ls][r] = a_seq
        report.rows_relabeled = changed
        ins = col("_atom_site.pdbx_pdb_ins_code")
        if policy.renumber_insertions and ins is not None and cols[0]:
            nrows = len(cols[0])
            top = {}
            for r in range(nrows):
                try:
                    top[cols[aa][r]] = max(top.get(cols[aa][r], 0),
                                           int(cols[asq][r]))
                except ValueError:
                    pass
            newnum = {}
            for r in range(nrows):
                if cols[ins][r] in (".", "?"):
                    continue
                k = (cols[aa][r], cols[asq][r], cols[ins][r])
                if k not in newnum:
                    top[k[0]] = top.get(k[0], 0) + 1
                    newnum[k] = str(top[k[0]])
            for r in range(nrows):
                k = (cols[aa][r], cols[asq][r], cols[ins][r])
                if k in newnum:
                    cols[ls][r] = newnum[k]
                    cols[asq][r] = newnum[k]
                    cols[ins][r] = "?"
            report.insertions_renumbered = len(newnum)
            report.insertion_map = {
                f"{k[0]}:{k[1]}{k[2]}": v for k, v in newnum.items()}
            if newnum:
                try:
                    ll = block.find_loop("_struct_conn.id").get_loop()
                except Exception:  # no loop-form _struct_conn
                    ll = None
                if ll is not None:
                    lt = [t.lower() for t in ll.tags]
                    lw = len(lt)
                    lf = list(ll.values)
                    lc = [lf[c::lw] for c in range(lw)]
                    moved = 0
                    for s in ("1", "2"):
                        names = (f"_struct_conn.ptnr{s}_auth_asym_id",
                                 f"_struct_conn.ptnr{s}_auth_seq_id",
                                 f"_struct_conn.pdbx_ptnr{s}_pdb_ins_code")
                        if all(nm in lt for nm in names):
                            ia, isq, iin = [lt.index(nm) for nm in names]
                            for row in range(len(lc[0])):
                                k = (lc[ia][row], lc[isq][row], lc[iin][row])
                                if k in newnum:
                                    lc[isq][row] = newnum[k]
                                    lc[iin][row] = "?"
                                    moved += 1
                    if moved:
                        ll.set_all_values(lc)
                    report.links_renumbered = moved
        report.chain_relabel = {
            k: (chr(ord("A") + v) if v < 26 else f"ordinal {v + 1}")
            for k, v in order.items()}
        dirty = True

    if dirty:
        if hasattr(loop, "set_all_values"):
            loop.set_all_values(cols)
        else:
            new_loop = block.init_loop("", list(loop.tags))
            for r in range(len(cols[0]) if cols else 0):
                new_loop.add_row([c[r] for c in cols])
    doc.write_file(str(dst))
    return report


def link_residue_pairs(meta: CifMetadata, ob_atoms: Sequence[ObAtomView],
                       kinds=("covalent", "metal_coordination")):
    """Resolve _struct_conn rows to Open Babel residue identifiers.

    Returns ([(conn_id, (resname, chain, resnum), (resname, chain, resnum))],
    n_skipped). Links to symmetry mates and links whose atoms cannot be
    resolved or matched are skipped. Call BEFORE AddPolarHydrogens.
    """
    mapping = map_to_openbabel(meta, ob_atoms)
    by_idx = {o.idx: o for o in ob_atoms}
    index = _atom_index(meta.atoms)
    out, skipped = [], 0
    for link in meta.links:
        if link.kind not in kinds:
            continue
        if (link.ptnr1.symmetry not in IDENTITY_SYMMETRY
                or link.ptnr2.symmetry not in IDENTITY_SYMMETRY):
            skipped += 1
            continue
        ends = []
        for ref in (link.ptnr1, link.ptnr2):
            hits = _resolve(ref, index)
            if len(hits) != 1 or hits[0].row not in mapping.matched:
                break
            o = by_idx[mapping.matched[hits[0].row]]
            ends.append((o.resname, o.chain, o.resnum))
        else:
            out.append((link.conn_id, ends[0], ends[1]))
            continue
        skipped += 1
    return out, skipped


def author_to_ob_chains(meta: CifMetadata) -> dict[str, tuple[str, ...]]:
    """Polymer author chain ID -> Open Babel chain letter(s)."""
    ob = expected_ob_chains(meta)
    out = defaultdict(set)
    for a in meta.atoms:
        if a.label_seq is not None:
            out[a.auth_asym].add(ob[a.label_asym])
    return {k: tuple(sorted(v)) for k, v in out.items()}


def check_chain_request(meta: CifMetadata, requested) -> list[Issue]:
    """Accept a requested chain ID only if it means the same polymer chain
    as an author ID and as an Open Babel chain letter. PLIP passes requested
    IDs straight to Open Babel's letters, so anything else could silently
    select a different chain than the user intended."""
    ob = expected_ob_chains(meta)
    polymer_authors = defaultdict(set)  # Open Babel letter -> author IDs
    for a in meta.atoms:
        if a.label_seq is not None:
            polymer_authors[ob[a.label_asym]].add(a.auth_asym)
    by_author = author_to_ob_chains(meta)
    issues = []
    for r in requested:
        as_author = by_author.get(r, ())
        as_ob = polymer_authors.get(r, set())
        if as_author == (r,) and as_ob == {r}:
            continue
        if not as_author and not as_ob:
            issues.append(Issue(
                "error", "CHAIN_REQUEST_UNKNOWN",
                f"chain {r!r} is not a polymer chain in this file", r))
        else:
            issues.append(Issue(
                "error", "CHAIN_REQUEST_AMBIGUOUS",
                f"chain {r!r}: as an author ID it is Open Babel chain "
                f"{list(as_author) or 'none'}; as an Open Babel chain it is "
                f"author chain {sorted(as_ob) or 'none'}. PLIP would use the "
                "Open Babel meaning, so this request is refused", r))
    return issues


def precheck_cif(path, policy: SupportPolicy = STRICT_V1) -> CifMetadata:
    """Gemmi-only checks, to run BEFORE Open Babel reads the file.

    Raises UnsupportedCifError for every error that needs no Open Babel
    data (multiple models, altlocs, insertion codes, multi-character
    chains, chain-letter overflow). Returns the metadata so it can be
    passed on to validate_direct_cif(meta=...).
    """
    meta = read_cif_metadata(path)
    errors = [i for i in check_supported(meta, policy)
              if i.severity == "error"]
    if errors:
        raise UnsupportedCifError(errors)
    return meta


def validate_direct_cif(path, obmol, requested_chains=(),
                        policy: SupportPolicy = STRICT_V1, meta=None):
    """Metadata checks + Open Babel mapping + chain-request check.

    Call BEFORE AddPolarHydrogens. Raises UnsupportedCifError on any
    error-severity issue (including Open Babel atomic number 0). Returns
    (metadata, issues) so callers can log warnings. Does not validate
    bond orders, protonation, aromaticity or interactions.
    """
    if meta is None:
        meta = read_cif_metadata(path)
    issues = list(check_supported(meta, policy))
    issues += map_to_openbabel(meta, extract_ob_atoms(obmol)).issues
    issues += check_chain_request(meta, list(requested_chains))
    raise_if_errors(issues)
    return meta, issues


def raise_if_errors(issues):
    errors = [i for i in issues if i.severity == "error"]
    if errors:
        raise UnsupportedCifError(errors)


# ----------------------------------------------------- Open Babel mapping
def extract_ob_atoms(obmol) -> list[ObAtomView]:
    """Call BEFORE AddPolarHydrogens so added H never count as unmatched."""
    from openbabel import openbabel as ob  # the only Open Babel touchpoint

    views = []
    for atom in ob.OBMolAtomIter(obmol):
        res = atom.GetResidue()
        views.append(ObAtomView(
            atom.GetIdx(), atom.GetAtomicNum(),
            res.GetName().strip().upper() if res else "",
            res.GetAtomID(atom).strip().upper() if res else "",
            str(res.GetChain()).strip() if res else "",
            int(res.GetNum()) if res else 0,
            (atom.GetX(), atom.GetY(), atom.GetZ())))
    return views


def _compatible(a: CifAtom, o: ObAtomView, tol):
    return (o.resname in (a.label_comp.upper(), a.auth_comp.upper())
            and o.atom_name in (a.label_atom.upper(), a.auth_atom.upper())
            and math.dist(a.xyz, o.xyz) <= tol)


def _match_by_content(atoms, ob_atoms, tol):
    by_name = defaultdict(list)
    for o in ob_atoms:
        by_name[o.atom_name].append(o)
    proposed, ambiguous = {}, {}
    for a in atoms:
        names = {a.label_atom.upper(), a.auth_atom.upper()}
        cands = {o.idx: o for n in names for o in by_name.get(n, ())
                 if _compatible(a, o, tol)}
        if len(cands) == 1:
            proposed[a.row] = next(iter(cands))
        elif len(cands) > 1:
            ambiguous[a.row] = tuple(sorted(cands))
    uses = Counter(proposed.values())
    matched = {}
    for row, idx in proposed.items():
        if uses[idx] == 1:
            matched[row] = idx
        else:
            ambiguous[row] = (idx,)  # many CIF atoms -> one OB atom
    return matched, ambiguous


def _basis(atoms_by_row, matched, ob_by_idx):
    def tag(ob_value, candidates):
        hits = sorted(k for k, v in candidates.items()
                      if v is not None and v == ob_value)
        return "+".join(hits) or "neither"

    counts = {"chain": Counter(), "resnum": Counter(), "atom_name": Counter()}
    for row, idx in matched.items():
        a, o = atoms_by_row[row], ob_by_idx[idx]
        counts["chain"][tag(o.chain, {"auth": a.auth_asym, "label": a.label_asym})] += 1
        counts["resnum"][tag(o.resnum, {"auth": a.auth_seq, "label": a.label_seq})] += 1
        counts["atom_name"][tag(o.atom_name, {"auth": a.auth_atom.upper(),
                                              "label": a.label_atom.upper()})] += 1
    return {k: dict(v) for k, v in counts.items()}


def map_to_openbabel(meta: CifMetadata, ob_atoms: Sequence[ObAtomView],
                     tol: float = COORD_TOL) -> AtomMapping:
    atoms = meta.atoms
    ob_by_idx = {o.idx: o for o in ob_atoms}
    ordered = (len(atoms) == len(ob_atoms)
               and all(_compatible(a, o, tol) for a, o in zip(atoms, ob_atoms)))
    if ordered:
        matched, ambiguous = {a.row: o.idx for a, o in zip(atoms, ob_atoms)}, {}
    else:
        matched, ambiguous = _match_by_content(atoms, ob_atoms, tol)

    atoms_by_row = {a.row: a for a in atoms}
    unmatched_cif = tuple(a.row for a in atoms
                          if a.row not in matched and a.row not in ambiguous)
    used = set(matched.values())
    unmatched_ob = tuple(o.idx for o in ob_atoms if o.idx not in used)

    issues = []
    for row in unmatched_cif:
        a = atoms_by_row[row]
        issues.append(Issue("error", "ATOM_UNMATCHED",
                            f"CIF id {a.atom_site_id} {a.label_comp} {a.label_atom} "
                            "has no Open Babel counterpart", a))
    for row, cands in ambiguous.items():
        a = atoms_by_row[row]
        issues.append(Issue("error", "ATOM_AMBIGUOUS",
                            f"CIF id {a.atom_site_id} maps to OB {cands}", a))
    for idx in unmatched_ob:
        issues.append(Issue("error", "OB_ATOM_UNMATCHED",
                            f"OB atom {idx} has no CIF counterpart "
                            "(added H? call before AddPolarHydrogens)",
                            ob_by_idx[idx]))
    for row, idx in matched.items():
        a, o = atoms_by_row[row], ob_by_idx[idx]
        if o.atomic_num == 0:
            issues.append(Issue(
                "error", "OB_ELEMENT_UNRECOGNIZED",
                f"CIF id {a.atom_site_id} {a.label_comp} {a.label_atom} "
                f"(type_symbol {a.type_symbol!r}, Z={a.atomic_num}): "
                "Open Babel atomic number 0", a))
        elif a.atomic_num and o.atomic_num != a.atomic_num:
            issues.append(Issue(
                "error", "ELEMENT_MISMATCH",
                f"CIF id {a.atom_site_id}: Z={a.atomic_num} vs Open Babel "
                f"Z={o.atomic_num}", a))

    # An Open Babel residue is named once, by the first atom that creates it.
    # Residues sharing (chain, resnum) (e.g. glycans, label_seq_id '.') keep
    # the first name, so later atoms fail the name check above. Say so once.
    leftover_ob = [ob_by_idx[i] for i in unmatched_ob]
    name_mismatch = defaultdict(set)
    for row in unmatched_cif:
        a = atoms_by_row[row]
        names = (a.label_atom.upper(), a.auth_atom.upper())
        for o in leftover_ob:
            if o.atom_name in names and math.dist(a.xyz, o.xyz) <= tol:
                name_mismatch[(o.chain, o.resnum, o.resname)].add(a.label_comp)
                break
    for (chain, num, name), comps in sorted(name_mismatch.items()):
        issues.append(Issue(
            "error", "OB_RESIDUE_NAME_MISMATCH",
            f"Open Babel residue ({chain!r}, {num}) is named {name!r} but "
            f"also holds CIF atoms of {sorted(comps)}; residues sharing "
            "(chain, number) keep the first residue's name",
            (chain, num)))

    expected = expected_ob_chains(meta)
    seen_chain = set()
    for row, idx in matched.items():
        a, o = atoms_by_row[row], ob_by_idx[idx]
        want = expected[a.label_asym]
        key = (a.label_asym, want, o.chain)
        if o.chain != want and key not in seen_chain:
            seen_chain.add(key)
            issues.append(Issue(
                "warning", "OB_CHAIN_UNEXPECTED",
                f"label_asym {a.label_asym!r}: expected Open Babel chain "
                f"{want!r} (first-appearance ordinal), got {o.chain!r}", a))

    # PLIP identity is Open Babel's (chain, resnum). Observed: hetero residues
    # all get resnum 0, so every water in a chain collapses into one Open
    # Babel residue. Report any (chain, resnum) holding several CIF residues.
    groups = defaultdict(set)
    for row, idx in matched.items():
        a, o = atoms_by_row[row], ob_by_idx[idx]
        groups[(o.chain, o.resnum)].add(
            (a.label_asym, a.label_seq, a.auth_asym, a.auth_seq,
             a.ins_code or "", a.label_comp))
    for (chain, num), keys in sorted(groups.items()):
        if len(keys) > 1:
            comps = {k[5] for k in keys}
            sev = "warning" if comps == {"HOH"} else "error"
            issues.append(Issue(
                sev, "OB_RESIDUE_MERGES_CIF_RESIDUES",
                f"Open Babel residue ({chain!r}, {num}) contains "
                f"{len(keys)} distinct CIF residues ({sorted(comps)})",
                (chain, num)))

    return AtomMapping(matched, unmatched_cif, unmatched_ob, ambiguous,
                       _basis(atoms_by_row, matched, ob_by_idx),
                       tuple(issues), ordered)


if __name__ == "__main__":  # python3 -m plip.structure.cif_metadata FILE.cif
    meta = read_cif_metadata(sys.argv[1])
    issues = check_supported(meta)
    print(f"atoms={len(meta.atoms)} models={meta.models} links={len(meta.links)} "
          f"modres={len(meta.modres)} altlocs={sorted(meta.altlocs)}")
    try:
        from openbabel import pybel
        mol = next(pybel.readfile("mcif", sys.argv[1]))
        mapping = map_to_openbabel(meta, extract_ob_atoms(mol.OBMol))
        issues += list(mapping.issues)
        print(f"row-order match={mapping.used_row_order} basis={mapping.ob_identifier_basis}")
        views = {v.idx: v for v in extract_ob_atoms(mol.OBMol)}
        by_row = {a.row: a for a in meta.atoms}
        examples = defaultdict(set)
        for row, idx in mapping.matched.items():
            a = by_row[row]
            if a.label_seq is None:  # hetero atoms and waters
                v = views[idx]
                examples[a.label_comp].add(
                    (a.label_asym, a.auth_asym, a.auth_seq, v.chain, v.resnum))
        for comp in sorted(examples):
            keys = sorted(examples[comp], key=repr)
            print(f"hetero {comp}: {len(keys)} residue key(s); "
                  "(label_asym, auth_asym, auth_seq) -> (OB chain, OB resnum)")
            for item in keys[:3]:
                print("   ", item)
    except ImportError:
        print("openbabel unavailable; mapping skipped")
    for i in issues:
        if i.code == "OB_RESIDUE_MERGES_CIF_RESIDUES":
            print("merge:", i.severity, i.ref, i.message)
    for code, n in sorted(Counter((i.severity, i.code) for i in issues).items()):
        print(code, n)

