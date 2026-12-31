"""Path helpers for the PLIP test suite."""
import os

TEST_DIR = os.path.dirname(os.path.abspath(__file__))


def pdb_path(name: str) -> str:
    return os.path.join(TEST_DIR, 'pdb', name)

def cif_path(name: str) -> str:
    return os.path.join(TEST_DIR, 'cif', name)

def xml_path(name: str) -> str:
    return os.path.join(TEST_DIR, 'xml', name)


def special_path(name: str) -> str:
    return os.path.join(TEST_DIR, 'special', name)
