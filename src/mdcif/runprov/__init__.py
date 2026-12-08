"""Draft the ``simulation`` block of a provenance YAML from the files an MD run wrote.

``mdcif provenance RUN_DIR|FILES...`` (or :func:`extract`) recognises the engine (AMBER,
GROMACS, NAMD, OpenMM, MELD) and each file's role from its content, reads the values the files
state, and resolves them into one value per field, each with its source and confidence. Unknown
values stay empty; conflicting ones are left empty or flagged for review. Scripts are read
statically (Python with ``ast``) and never run; pickles are never loaded.

The file parsers are mddbmeta's (pinned in ``environment.yml``); this package adds replica
exchange, pressure, the mdcif field mapping and the report. See ``docs/runprov.md``.
"""

from .core import Extraction, ExtractionError, extract

__all__ = ["Extraction", "ExtractionError", "extract"]
