"""Structure file handling.

Single-parse loading: get_structure() parses a file exactly once and
returns the Structure, or None with an explanation on stderr (the previous
version validated by parsing the whole file, then parsed it a second time,
and printed errors to stdout).

Supported formats: .pdb / .ent (PDB format) and .cif / .mmcif (mmCIF),
each optionally gzip-compressed (.gz). Parser instances are cached per
parser kind, so .pdb and .ent share one PDBParser.
"""

import gzip
import sys
from pathlib import Path
from typing import Optional, Tuple, Union

from Bio.PDB import MMCIFParser, PDBParser, Structure

# Parser cache, keyed by parser kind ('pdb' / 'cif') rather than by suffix,
# so format aliases (.ent for PDB) share instances.
_parsers = {}

_KIND_BY_SUFFIX = {
    '.pdb': 'pdb',
    '.ent': 'pdb',
    '.cif': 'cif',
    '.mmcif': 'cif',
}


def file_type(file_path) -> str:
    """Get file extension in lowercase."""
    return str(Path(file_path).suffix).lower()


def _split_gzip(file_path) -> Tuple[Path, bool]:
    """Split a path into (base_path, is_gzip), stripping a trailing .gz."""
    path = Path(file_path)
    if path.name.lower().endswith('.gz'):
        return path.with_name(path.name[:-3]), True
    return path, False


def file_parser(file_path) -> Optional[Union[MMCIFParser, PDBParser]]:
    """Get or create the parser for a file's type.

    Gzip-compressed inputs (.pdb.gz, .ent.gz, .cif.gz, .mmcif.gz) resolve
    through the compressed base extension. Unknown extensions return None.
    """
    base_path, _is_gzip = _split_gzip(file_path)
    kind = _KIND_BY_SUFFIX.get(base_path.suffix.lower())
    if kind is None:
        return None
    if kind not in _parsers:
        _parsers[kind] = (MMCIFParser(QUIET=True) if kind == 'cif'
                          else PDBParser(QUIET=True))
    return _parsers[kind]


def _parse_once(file_path, structure_id: str
                ) -> Tuple[Optional[Structure.Structure], Optional[str]]:
    """Parse a file exactly once.

    Returns (structure, None) on success, or (None, message) on failure.
    The message explains the failure (including whether the input looks
    binary) and is meant for stderr.
    """
    parser = file_parser(file_path)
    base_path, is_gzip = _split_gzip(file_path)
    suffix_desc = base_path.suffix.lower() or file_type(file_path)

    if parser is None:
        return None, (
            f"Unknown file type for {file_path} "
            f"(supported: {', '.join(sorted(_KIND_BY_SUFFIX))}, optionally .gz)"
        )

    try:
        if is_gzip:
            # Open the .gz file itself (gzip decompresses transparently);
            # base_path is only for extension resolution.
            with gzip.open(Path(file_path), 'rt') as handle:
                structure = parser.get_structure(structure_id, handle)
        else:
            structure = parser.get_structure(structure_id, file_path)
    except FileNotFoundError:
        return None, f"File not found - {file_path}"
    except UnicodeDecodeError:
        return None, (
            f"{file_path} appears to be binary data, not {suffix_desc} text "
            f"— cannot parse"
        )
    except Exception as e:
        # Malformed input: report the exception type and message rather
        # than swallowing it silently (the API contract of returning None
        # stands; the explanation now exists).
        return None, (
            f"{file_path} could not be parsed as {suffix_desc} file "
            f"({type(e).__name__}: {e})"
        )

    try:
        next(structure.get_models())
    except StopIteration:
        return None, f"no valid model can be extracted from {file_path}"

    return structure, None


def validate_file(file_path) -> bool:
    """Validate that a file exists and parses as a structure.

    Boolean API preserved (tests and callers depend on it); shares the
    single-parse path with get_structure. Explanations go to stderr.
    """
    _structure, message = _parse_once(file_path, 'validate')
    if message is not None:
        print(f"Error: {message}", file=sys.stderr)
        return False
    return True


def get_structure(file_path) -> Optional[Structure.Structure]:
    """Load and return structure from file, or None if invalid.

    Parses exactly once (the previous version parsed twice: once inside
    validate_file, once here). Failures are explained on stderr.
    """
    structure, message = _parse_once(file_path, 'structure')
    if message is not None:
        print(f"Error: {message}", file=sys.stderr)
        return None
    return structure