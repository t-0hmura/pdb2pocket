"""pdb2pocket: active-site model extraction, a standalone port of ``pdb2reaction extract``."""

__version__ = "2.1.0"

from pdb2pocket.extract import extract_api  # noqa: E402

__all__ = ["__version__", "extract_api"]
