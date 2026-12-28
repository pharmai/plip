#! /usr/bin/env python
"""
Protein-Ligand Interaction Profiler - Analyze and visualize protein-ligand interactions in PDB files.
plipcmd.py - Main script for PLIP command line execution.
"""

# system imports
import argparse
import logging
import multiprocessing
import os
import sys
import ast
from argparse import ArgumentParser
from typing import NamedTuple
import math
import re
import gzip
import shutil
import tempfile
import urllib.error
import urllib.request

from plip.basic import config, logger

logger = logger.get_logger()

from plip.basic.config import __version__
from plip.basic.parallel import parallel_fn, run_with_config
from plip.basic.remote import VisualizerData
from plip.exchange.report import StructureReport
from plip.exchange.webservices import fetch_pdb
from plip.structure.preparation import create_folder_if_not_exists, extract_pdbid
from plip.structure.preparation import tilde_expansion, PDBComplex


class Threshold(NamedTuple):
    name: str
    type: str

description = f"The Protein-Ligand Interaction Profiler (PLIP) Version {__version__} " \
              "is a command-line based tool to analyze interactions in a protein-ligand complex. " \
              "If you are using PLIP in your work, please cite: " \
              f"{config.__citation_information__} " \
              f"Supported and maintained by: {config.__maintainer__}"

def positive_integer(value):
    """Parse a positive integer for a command-line option."""
    try:
        number = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("must be a positive integer") from exc

    if number <= 0:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def threshold_limiter(aparser, arg):
    arg = float(arg)
    if not math.isfinite(arg) or arg <= 0:
        aparser.error("All thresholds must be finite values larger than zero.")
    return arg


def parse_report_filename(parser: ArgumentParser, name_config: str | None) -> str | None:
    if name_config is not None:
        dir_part, name_config = os.path.split(name_config)
        if not name_config:  # provided filename is a directory.
            parser.error(f"Report filename must be a file basename not a directory.")
        if dir_part:  # provided filename contains a directory, but file will be written to outpath.
            logger.warning(f"Report will be written to {config.OUTPATH}")
        base_extensions = name_config.split(".")
        name_config = base_extensions[0]  # remove all file extensions
        if not name_config:
            parser.error("Report name must have a non-empty prefix.")

        if len(base_extensions) > 1:  # Print a warning when improper file extensions were given.
            first_ext_invalid = base_extensions[1] not in ["xml", "txt"]
            non_compressed_warning = not config.COMPRESS and (len(base_extensions) > 2 or first_ext_invalid)
            compressed_warning = config.COMPRESS and (len(base_extensions) == 2 or (len(base_extensions) >= 3 and (
                        len(base_extensions) > 3 or (first_ext_invalid or base_extensions[2] != "gz"))))
            if non_compressed_warning or compressed_warning:
                logger.warning("Improper report filename extension(s) will be replaced.")
    return name_config


CIF_SUFFIXES = (".cif", ".mmcif")


def cif_kind(path: str) -> tuple[bool, bool]:
    """Return (is mmCIF, is gzipped) from the file name."""
    low = path.lower()
    if low.endswith(".gz"):
        return low[:-3].endswith(CIF_SUFFIXES), True
    return low.endswith(CIF_SUFFIXES), False


def input_stem(path: str) -> str:
    """File name without extension; .cif.gz counts as one extension."""
    base = os.path.basename(path)
    if cif_kind(path) == (True, True):
        base = base[:-3]
    return os.path.splitext(base)[0]


def looks_like_cif(text: str) -> bool:
    """True if the first non-blank, non-comment line starts a CIF data block."""
    for line in text[:10000].splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        return line.lower().startswith("data_")
    return False


def process_cif_string(text: str, outpath: str, batch_idx: int | None = None) -> None:
    """Analyse mmCIF text (stdin) through a temporary file."""
    tmpdir = tempfile.mkdtemp(prefix="plip_stdin_")
    try:
        cifpath = os.path.join(tmpdir, "from_stdin.cif")
        with open(cifpath, "w", encoding="utf-8") as handle:
            handle.write(text)
        process_pdb(cifpath, outpath, batch_idx=batch_idx)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def process_pdb(pdbfile: str, outpath: str, as_string: bool = False, batch_idx: int | None = None) -> None:
    """Analysis of a single PDB file with optional chain filtering."""
    if not as_string:
        gz_cif = cif_kind(pdbfile) == (True, True)
        if gz_cif:
            tmpdir = tempfile.mkdtemp(prefix="plip_cif_")
            try:
                plain = os.path.join(tmpdir, input_stem(pdbfile) + ".cif")
                try:
                    with gzip.open(pdbfile, "rb") as src, open(plain, "wb") as dst:
                        shutil.copyfileobj(src, dst)
                except (OSError, EOFError) as exc:
                    logger.error('cannot decompress %s: %s', pdbfile, exc)
                    sys.exit(1)
                process_pdb(plain, outpath, batch_idx=batch_idx)
            finally:
                shutil.rmtree(tmpdir, ignore_errors=True)
            return
    if not as_string:
        pdb_file_name = pdbfile.split('/')[-1]
        startmessage = f'starting analysis of {pdb_file_name}'
    else:
        startmessage = 'starting analysis from STDIN'
    logger.info(startmessage)
    mol = PDBComplex()
    mol.output_path = outpath
    is_cif = not as_string and cif_kind(pdbfile)[0]
    if is_cif:
        try:
            mol.load_mmcif_openbabel(pdbfile)
        except (ValueError, RuntimeError, OSError) as exc:
            print(f"Error loading mmCIF: {exc}", file=sys.stderr)
            sys.exit(1)
    else:
        mol.load_pdb(pdbfile, as_string=as_string)
    for ligand in mol.ligands:
        mol.characterize_complex(ligand)

    create_folder_if_not_exists(outpath)

    maxthreads = min(config.MAXTHREADS, len(mol.interaction_sets))

    ######################################
    # PyMOL Visualization (parallelized) #
    ######################################

    if config.PYMOL or config.PICS:
        from plip.visualization.visualize import visualize_in_pymol
        complexes = [VisualizerData(mol, site) for site in sorted(mol.interaction_sets)
                     if not len(mol.interaction_sets[site].interacting_res) == 0]
#        if maxthreads > 1:
#            logger.info(f'generating visualizations in parallel on {maxthreads} cores')
#            parfn = parallel_fn(visualize_in_pymol)
#            parfn(complexes, processes=maxthreads)
        if maxthreads > 1:
            logger.info(f'generating visualizations in parallel on {maxthreads} cores')
            config_names = (
                "PEPTIDES", "CHAINS", "REGIONS", "INTRA",
                "VERBOSE", "SILENT", "MODEL", "DNARECEPTOR",
                "PYMOL", "PICS", "OUTPATH",
            )
            config_values = {name: getattr(config, name) for name in config_names}

            parfn = parallel_fn(run_with_config)
            parfn(
                complexes,
                processes=maxthreads,
                function=visualize_in_pymol,
                config_values=config_values,
            )
        else:
            [visualize_in_pymol(plcomplex) for plcomplex in complexes]

    # Generate the report files
    if config.XML or config.TXT:
        # set default filename prefix
        name = mol.pymol_name.upper() if as_string else os.path.splitext(os.path.basename(pdbfile))[0]
        # for batch processing add batch index to custom report names
        idx_str = f"_{batch_idx}" if batch_idx is not None else ""
        outprefix = f"{name}_report" if config.OUTPUTFILENAME is None else f"{config.OUTPUTFILENAME}{idx_str}"
        streport = StructureReport(mol, outputprefix=outprefix)

        if config.XML:  # Generate report in xml format
            streport.write_xml(as_string=config.STDOUT)

        if config.TXT:  # Generate report in txt (rst) format
            streport.write_txt(as_string=config.STDOUT)


def download_structure(inputpdbid: str) -> tuple[str, str]:
    """Given a PDB ID, downloads the corresponding PDB structure.
    Checks for validity of ID and handles error while downloading.
    Returns the path of the downloaded file."""
    try:
        if len(inputpdbid) != 4 or extract_pdbid(inputpdbid.lower()) == 'UnknownProtein':
            logger.error(f'invalid PDB-ID (wrong format): {inputpdbid}')
            sys.exit(1)
        pdbfile, pdbid = fetch_pdb(inputpdbid.lower())
        pdbpath = tilde_expansion('%s/%s.pdb' % (config.BASEPATH.rstrip('/'), pdbid))
        create_folder_if_not_exists(config.BASEPATH)
        with open(pdbpath, 'w') as g:
            g.write(pdbfile)
        logger.info(f'file downloaded as {pdbpath}')
        return pdbpath, pdbid

    except ValueError:  # Invalid PDB ID, cannot fetch from RCBS server
        logger.error(f'PDB-ID does not exist: {inputpdbid}')
        sys.exit(1)


def download_cif(inputpdbid: str) -> tuple[str, str]:
    """Download the mmCIF file of a PDB ID into the output directory."""
    if len(inputpdbid) != 4 or extract_pdbid(inputpdbid.lower()) == 'UnknownProtein':
        logger.error(f'invalid PDB-ID (wrong format): {inputpdbid}')
        sys.exit(1)
    pdbid = inputpdbid.lower()
    url = f'https://files.rcsb.org/download/{pdbid}.cif'
    try:
        with urllib.request.urlopen(url, timeout=60) as response:
            data = response.read()
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            logger.error(f'PDB-ID does not exist: {inputpdbid}')
        else:
            logger.error(f'download of {url} failed: HTTP {exc.code}')
        sys.exit(1)
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        logger.error(f'download of {url} failed: {exc}')
        sys.exit(1)
    if not looks_like_cif(data.decode('utf-8', errors='replace')):
        logger.error(f'{url} did not return an mmCIF file')
        sys.exit(1)
    create_folder_if_not_exists(config.BASEPATH)
    cifpath = tilde_expansion('%s/%s.cif' % (config.BASEPATH.rstrip('/'), pdbid))
    with open(cifpath, 'wb') as handle:
        handle.write(data)
    logger.info(f'file downloaded as {cifpath}')
    return cifpath, pdbid


def remove_duplicates(slist: list[str]) -> list[str]:
    """Checks input lists for duplicates and returns
    a list with unique entries"""
    unique = list(dict.fromkeys(slist))
    difference = len(slist) - len(unique)
    if difference == 1:
        logger.info('removed one duplicate entry from input list')
    if difference > 1:
        logger.info(f'Removed {difference} duplicate entries from input list')
    return unique


def run_analysis(inputstructs: list[str] | None, inputpdbids: list[str] | None,
                 fetch_cif: bool = False) -> None:
    """Main function. Calls functions for processing, report generation and visualization."""
    pdbid, pdbpath = None, None
    batch_idx = None
    # @todo For multiprocessing, implement better stacktracing for errors
    # Print title and version
    logger.info(f'Protein-Ligand Interaction Profiler (PLIP) {__version__}')
    logger.info(f'brought to you by: {config.__maintainer__}')
    logger.info(f'please cite: {config.__citation_information__}')

    if inputstructs is not None:  # Process PDB file(s)
        num_structures = len(inputstructs)
        inputstructs = remove_duplicates(inputstructs)
        # Default report names use the input basename. Reject collisions
        # before processing any structures.
        if (config.XML or config.TXT) and not config.STDOUT and config.OUTPUTFILENAME is None:
            report_names = set()
            for inputstruct in inputstructs:
                if inputstruct == "-":
                    continue  # The stdin report name is determined later.
                name = input_stem(inputstruct)
                report_name = os.path.normcase(name + "_report")
                if report_name in report_names:
                    logger.error(
                        "duplicate default report name for input: %s; "
                        "use --name to choose a batch report prefix",
                        inputstruct,
                    )
                    sys.exit(1)
                report_names.add(report_name)

        for idx, inputstruct in enumerate(inputstructs):
            read_from_stdin = inputstruct == '-'
            batch_idx = idx if num_structures > 1 else None
            if inputstruct == '-':  # @expl: when user gives '-' as input, pdb file is read from stdin
                inputstruct = sys.stdin.read()
                if config.RAWSTRING:
                    if sys.version_info < (3,):
                        inputstruct = bytes(inputstruct).decode('unicode_escape')  # @expl: in Python2, the bytes object is just a string.
                    else:
                        inputstruct = bytes(inputstruct, 'utf8').decode('unicode_escape')
            else:
                try:
                    file_size = os.path.getsize(inputstruct)
                except OSError as exc:
                    logger.error('cannot access PDB file %s: %s', inputstruct, exc)
                    sys.exit(1)
                if file_size == 0:
                    logger.error('empty PDB file: %s', inputstruct)
                    sys.exit(1)
            if read_from_stdin and looks_like_cif(inputstruct):
                process_cif_string(inputstruct, config.OUTPATH, batch_idx=batch_idx)
                continue
            process_pdb(inputstruct, config.OUTPATH, as_string=read_from_stdin, batch_idx=batch_idx)
    else:  # Try to fetch the current PDB structure(s) directly from the RCBS server
        num_pdbids = len(inputpdbids)
        inputpdbids = remove_duplicates(inputpdbids)
        for idx, inputpdbid in enumerate(inputpdbids):
            pdbpath, pdbid = (download_cif(inputpdbid) if fetch_cif
                              else download_structure(inputpdbid))
            if num_pdbids > 1:
                batch_idx = idx
            process_pdb(pdbpath, config.OUTPATH, batch_idx=batch_idx)

    if (pdbid is not None or inputstructs is not None) and config.BASEPATH is not None:
        if config.BASEPATH in ['.', './']:
            logger.info('finished analysis, find the result files in the working directory')
        else:
            logger.info(f'finished analysis, find the result files in {config.BASEPATH}')


def main() -> None:
    """Parse command line arguments and start main script for analysis."""
    parser = ArgumentParser(prog="PLIP", description=description)
    pdbstructure = parser.add_mutually_exclusive_group(required=True)  # Needs either PDB ID or file
    # '-' as file name reads from stdin
    pdbstructure.add_argument(
        "-f", "--file", dest="input", nargs="+",
        help="Local PDB or experimental mmCIF (.cif/.mmcif, optionally .gz); "
             "'-' reads PDB or mmCIF from stdin"
    )
    pdbstructure.add_argument("-i", "--input", dest="pdbid", nargs="+")
    outputgroup = parser.add_mutually_exclusive_group(required=False)  # Needs either outpath or stdout
    outputgroup.add_argument("-o", "--out", dest="outpath", default="./")
    outputgroup.add_argument("-O", "--stdout", dest="stdout", action="store_true", default=False,
                             help="Write to stdout instead of file")
    parser.add_argument("--rawstring", dest="use_raw_string", default=False, action="store_true",
                        help="Use Python raw strings for stdin")
    parser.add_argument("-v", "--verbose", dest="verbose", default=False, help="Turn on verbose mode",
                        action="store_true")
    parser.add_argument("-q", "--quiet", dest="quiet", default=False, help="Turn on quiet mode", action="store_true")
    parser.add_argument("-s", "--silent", dest="silent", default=False, help="Turn on silent mode", action="store_true")
    parser.add_argument("-p", "--pics", dest="pics", default=False, help="Additional pictures", action="store_true")
    parser.add_argument("-x", "--xml", dest="xml", default=False, help="Generate report file in XML format",
                        action="store_true")
    parser.add_argument("-t", "--txt", dest="txt", default=False, help="Generate report file in TXT (RST) format",
                        action="store_true")
    parser.add_argument("-z", "--gzip", dest="compress", default=False,
                        help="XML and TXT report files will be gzip compressed.", action="store_true")
    parser.add_argument("--name", dest="outputfilename", default=None,
                        help="Set a filename for the report TXT and XML files.")
    parser.add_argument("-y", "--pymol", dest="pymol", default=False, help="Additional PyMOL session files",
                        action="store_true")
    parser.add_argument("--maxthreads", dest="maxthreads", default=multiprocessing.cpu_count(),
                        help="Set maximum number of main threads (number of binding sites processed simultaneously)."
                             "If not set, PLIP uses all available CPUs if possible.",
                        type=positive_integer)
    parser.add_argument("--breakcomposite", dest="breakcomposite", default=False,
                        help="Don't combine ligand fragments with covalent bonds but treat them as single ligands for the analysis.",
                        action="store_true")
    parser.add_argument("--altlocation", dest="altlocation", default=False,
                        help="Also consider alternate locations for atoms (e.g. alternate conformations).",
                        action="store_true")
    parser.add_argument("--nofix", dest="nofix", default=False,
                        help="Turns off fixing of PDB files.",
                        action="store_true")
    parser.add_argument("--nofixfile", dest="nofixfile", default=False,
                        help="Turns off writing files for fixed PDB files.",
                        action="store_true")
    parser.add_argument("--nopdbcanmap", dest="nopdbcanmap", default=False,
                        help="Turns off calculation of mapping between canonical and PDB atom order for ligands.",
                        action="store_true")
    parser.add_argument("--dnareceptor", dest="dnareceptor", default=False,
                        help="Treat nucleic acids as part of the receptor structure (together with any present protein) instead of as a ligand.",
                        action="store_true")
    ligandtype = parser.add_mutually_exclusive_group()  # Either peptide/inter or intra mode
    ligandtype.add_argument("--peptides", "--inter", dest="peptides", default=[],
                            help="Allows to define one or multiple chains as peptide ligands or to detect inter-chain contacts",
                            nargs="+")
    ligandtype.add_argument("--intra", dest="intra", help="Allows to define one chain to analyze intra-chain contacts.")
    parser.add_argument("--keepmod", dest="keepmod", default=False,
                        help="Keep modified residues as ligands",
                        action="store_true")
    parser.add_argument("--nohydro", dest="nohydro", default=False,
                        help="Do not add polar hydrogens in case your structure already contains hydrogens.",
                        action="store_true")
    parser.add_argument("--cif-normalize", dest="cif_normalize", default=False,
                        action="store_true",
                        help="Direct mmCIF only: analyse a normalized copy written to the "
                             "output directory (upper-case element symbols fixed, one "
                             "alternate location kept per residue). All changes are logged.")
    parser.add_argument("--cif-author-ids", dest="cif_author_ids", default=False,
                        action="store_true",
                        help="With --cif-normalize: write author chain and residue "
                             "numbers into the normalized copy so waters and ligands "
                             "keep distinct numbers and share their polymer chain.")
    parser.add_argument("--model", dest="model", default=1, type=positive_integer,
                        help="Model number to be used for multi-model structures.")
    parser.add_argument("--fetch-cif", dest="fetch_cif", default=False,
                        action="store_true",
                        help="With -i: download the mmCIF file instead of the PDB file. "
                             "Implies --cif-normalize and --cif-author-ids.")
    # Optional threshold arguments, not shown in help
    thresholds = [Threshold(name='aromatic_planarity', type='angle'),
                  Threshold(name='hydroph_dist_max', type='distance'), Threshold(name='hbond_dist_max', type='distance'),
                  Threshold(name='hbond_don_angle_min', type='angle'), Threshold(name='pistack_dist_max', type='distance'),
                  Threshold(name='pistack_ang_dev', type='other'), Threshold(name='pistack_offset_max', type='distance'),
                  Threshold(name='pication_dist_max', type='distance'), Threshold(name='saltbridge_dist_max', type='distance'),
                  Threshold(name='halogen_dist_max', type='distance'), Threshold(name='halogen_acc_angle', type='angle'),
                  Threshold(name='halogen_don_angle', type='angle'), Threshold(name='halogen_angle_dev', type='other'),
                  Threshold(name='water_bridge_mindist', type='distance'), Threshold(name='water_bridge_maxdist', type='distance'),
                  Threshold(name='water_bridge_omega_min', type='angle'), Threshold(name='water_bridge_omega_max', type='angle'),
                  Threshold(name='water_bridge_theta_min', type='angle')]
    for t in thresholds:
        parser.add_argument('--%s' % t.name, dest=t.name, type=lambda val: threshold_limiter(parser, val),
                            help=argparse.SUPPRESS)

    # Add argument to define receptor and ligand chains
    ligandtype.add_argument("--chains", dest="chains", type=str,
                        help="Specify chains as receptor/ligand groups, e.g., '[['A'], ['B']]'. "
                             "Use format [['A'], ['B', 'C']] to define A as receptor, and B, C as ligands.")

    # Add argument to define receptor and ligand regions of the protein
    ligandtype.add_argument("--regions", dest="regions", type=str,
                        help="Specify protein regions as receptor/ligand groups by chain and residue numbers. "
                             "e.g., ({A: 1-20, 25, 26, 28}, {A: 54-63, B: 17-46}) to define residues"
                             "1-20, 25, 26, and 28 of chain A as ligand and residues 54-63 of chain A and residues"
                             "17-46 of chain B as receptor. Defining a receptor is optional. Multiple ligand-receptor"
                             "pairs can be parsed as a list of tuples [({A: 1-20}, {B: 17-46}), ({C: 5-43}, {D: 7})].")

    arguments = parser.parse_args()
    # configure log levels
    config.VERBOSE = True if arguments.verbose else False
    config.QUIET = True if arguments.quiet else False
    config.SILENT = True if arguments.silent else False
    if config.VERBOSE:
        logger.setLevel(logging.DEBUG)
    elif config.QUIET:
        logger.setLevel(logging.WARN)
    elif config.SILENT:
        logger.setLevel(logging.CRITICAL)
    else:
        logger.setLevel(config.DEFAULT_LOG_LEVEL)
    config.MAXTHREADS = arguments.maxthreads
    config.XML = arguments.xml
    config.TXT = arguments.txt
    config.COMPRESS = arguments.compress
    config.PICS = arguments.pics
    config.PYMOL = arguments.pymol
    config.STDOUT = arguments.stdout
    config.RAWSTRING = arguments.use_raw_string
    config.OUTPATH = arguments.outpath
    config.OUTPATH = tilde_expansion("".join([config.OUTPATH, '/'])
                                     if not config.OUTPATH.endswith('/') else config.OUTPATH)
    config.BASEPATH = config.OUTPATH  # Used for batch processing
    config.BREAKCOMPOSITE = arguments.breakcomposite
    config.ALTLOC = arguments.altlocation
    config.PEPTIDES = arguments.peptides
    config.INTRA = arguments.intra
    config.NOFIX = arguments.nofix
    config.NOFIXFILE = arguments.nofixfile
    config.NOPDBCANMAP = bool(arguments.nopdbcanmap or config.INTRA or config.PEPTIDES)
    config.KEEPMOD = arguments.keepmod
    config.DNARECEPTOR = arguments.dnareceptor
    config.OUTPUTFILENAME = arguments.outputfilename
    if config.OUTPUTFILENAME is not None:
        if config.XML or config.TXT:
            config.OUTPUTFILENAME = parse_report_filename(parser, config.OUTPUTFILENAME)
    config.NOHYDRO = arguments.nohydro
    config.MODEL = arguments.model
    config.CIF_NORMALIZE = arguments.cif_normalize
    config.CIF_AUTHOR_IDS = arguments.cif_author_ids
    if arguments.fetch_cif:
        if arguments.pdbid is None:
            parser.error("--fetch-cif requires -i/--input.")
        if not (config.CIF_NORMALIZE and config.CIF_AUTHOR_IDS):
            config.CIF_NORMALIZE = config.CIF_AUTHOR_IDS = True
            logger.info("--fetch-cif: enabling --cif-normalize and --cif-author-ids")
    if config.CIF_AUTHOR_IDS and not config.CIF_NORMALIZE:
        parser.error("--cif-author-ids requires --cif-normalize.")

    def expand_ranges(residue_ranges):
        """Expand a string such as '1-3, 5' into [1, 2, 3, 5]."""
        if not isinstance(residue_ranges, str):
            raise ValueError("Residue numbers must be a string.")

        res_list = []
        for part in residue_ranges.split(","):
            part = part.strip()
            if not re.fullmatch(r"[0-9]+(?:\s*-\s*[0-9]+)?", part):
                raise ValueError("Invalid residue number or range.")

            if "-" in part:
                start, end = (int(value) for value in part.split("-"))
                if start > end:
                    raise ValueError("Residue range is reversed.")
                res_list.extend(range(start, end + 1))
            else:
                res_list.append(int(part))

        return res_list

    try:
        # add inner quotes for Python backend and expand residue ranges to lists of residue numbers.
        if arguments.regions is None:
            config.REGIONS = None
        else:
            # add quotes around keys (chain IDs)
            quoted = re.sub(pattern=r'([{,]\s*)([a-zA-Z0-9_]+)\s*:', repl=r'\1"\2":', string=arguments.regions)
            # add quotes around values (residue numbers)
            quoted = re.sub(pattern=r':\s*([0-9,\s\-]+?)\s*(?=,\s*"[a-zA-Z0-9_]+":|})', repl=r': "\1"', string=quoted)
            # add comma to tuples with only one dictionary (without comma would not be treated as tuple)
            ensure_tuples = re.sub(r'\((\s*{[^{}]*}\s*)\)', r'(\1,)', quoted)
            config.REGIONS = ast.literal_eval(ensure_tuples)  # convert string to tuple(s) of one or two dictionaries
            if not isinstance(config.REGIONS, list):
                # embed single tuple in a list to give the regions config a consistent data structure
                config.REGIONS = [config.REGIONS]
            if (
                not config.REGIONS
                or not all(
                    isinstance(lig_rec, tuple)
                    and 1 <= len(lig_rec) <= 2
                    and all(isinstance(reg, dict) for reg in lig_rec)
                    and bool(lig_rec[0])
                    and all(
                        isinstance(chain, str) and chain
                        for reg in lig_rec
                        for chain in reg
                    )
                    for lig_rec in config.REGIONS
                )
            ):
                raise ValueError(
                    "Regions must contain a ligand dictionary and an "
                    "optional receptor dictionary."
                )
            config.REGIONS = [
                tuple(
                    {chain: expand_ranges(residues) for chain, residues in dct.items()}
                    for dct in lig_rec
                )
                for lig_rec in config.REGIONS
            ]
            config.REGIONS = [
                (lig_rec[0], None) if len(lig_rec) == 1 else (lig_rec[0], lig_rec[1])
                for lig_rec in config.REGIONS
            ]
    except (ValueError, SyntaxError):
        parser.error("The --regions option must be in the format '({A: 1-20, 25, 27}, {A: 54-63, B: 17-46})' Multiple region tuples can be given in a list.")


#    try:
#        # add inner quotes for python backend
#        if not arguments.chains:
#            config.CHAINS = None
#        else:
#            quoted_input = re.sub(r'(?<!["\'])\b([a-zA-Z0-9_]+)\b(?!["\'])', r'"\1"', arguments.chains)
#            config.CHAINS = ast.literal_eval(quoted_input)
#        if config.CHAINS and not all(isinstance(c, list) for c in config.CHAINS):
#            raise ValueError("Chains should be specified as a list of lists, e.g., '[[A], [B, C]]'.")
#    except (ValueError, SyntaxError):
#        parser.error("The --chains option must be in the format '[[A], [B, C]]'.")
#
# The code currently checks that the supplied groups are lists,
# but it doesn’t require exactly two groups. Later, PLIP accesses config.CHAINS[1],
# so an input such as [[A]] can cause an IndexError during analysis.
    try:
        if arguments.chains is None:
            config.CHAINS = None
        else:
            # Add quotes around unquoted chain identifiers.
            quoted_input = re.sub(
                r'(?<!["\'])\b([a-zA-Z0-9_]+)\b(?!["\'])',
                r'"\1"',
                arguments.chains,
            )
            chains = ast.literal_eval(quoted_input)

            if (
                not isinstance(chains, list)
                or len(chains) != 2
                or not all(isinstance(group, list) for group in chains)
                or not all(
                    isinstance(chain, str) and chain
                    for group in chains
                    for chain in group
                )
            ):
                raise ValueError("Expected two lists of chain identifiers.")

            config.CHAINS = chains
    except (ValueError, SyntaxError):
        parser.error("The --chains option must be in the format '[[A], [B, C]]'.")

    # Chain ligands are peptides; do not canonicalize them.
    if config.CHAINS:
        config.NOPDBCANMAP = True

    # Make sure we have pymol with --pics and --pymol
    if config.PICS or config.PYMOL:
        try:
            import pymol
        except ImportError:
            logger.error('PyMOL is required for the --pics and --pymol option')
            sys.exit(1)
    # Assign values to global thresholds
    for t in thresholds:
        tvalue = getattr(arguments, t.name)
        if tvalue is not None:
            if t.type == 'angle' and not 0 < tvalue < 180:  # Check value for angle thresholds
                parser.error("Threshold for angles need to have values within 0 and 180.")
            if t.type == 'distance':
                if tvalue > 10:  # Check value for angle thresholds
                    parser.error("Threshold for distances must not be larger than 10 Angstrom.")
                elif tvalue > config.BS_DIST + 1:  # Dynamically adapt the search space for binding site residues
                    config.BS_DIST = tvalue + 1
            setattr(config, t.name.upper(), tvalue)
    # Check additional conditions for interdependent thresholds
    if not config.HALOGEN_ACC_ANGLE > config.HALOGEN_ANGLE_DEV:
        parser.error("The halogen acceptor angle has to be larger than the halogen angle deviation.")
    if not config.HALOGEN_DON_ANGLE > config.HALOGEN_ANGLE_DEV:
        parser.error("The halogen donor angle has to be larger than the halogen angle deviation.")
    if not config.WATER_BRIDGE_MINDIST < config.WATER_BRIDGE_MAXDIST:
        parser.error("The water bridge minimum distance has to be smaller than the water bridge maximum distance.")
    if not config.WATER_BRIDGE_OMEGA_MIN < config.WATER_BRIDGE_OMEGA_MAX:
        parser.error("The water bridge omega minimum angle has to be smaller than the water bridge omega maximum angle")
    expanded_paths = tilde_expansion(arguments.input) if arguments.input is not None else None
    run_analysis(expanded_paths, arguments.pdbid, fetch_cif=arguments.fetch_cif)  # Start main script


if __name__ == '__main__':
    main()
