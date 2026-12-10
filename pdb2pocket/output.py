"""Console verbosity state and the console writer.

Ported from pdb2reaction ``core.output`` (verbosity state), the patched
``click.echo`` of ``core.utils`` (console gate, path shortening, blank lines)
and ``core.logging`` (DEBUG logging at ``-v 3``), reduced to what the
standalone ``extract`` command prints.
"""

from __future__ import annotations

import logging
from pathlib import Path
import re
import sys

import click


_VERBOSE_LEVEL = 0


def set_verbose_level(level: int) -> None:
    """Record the process-wide CLI verbosity level."""
    global _VERBOSE_LEVEL
    _VERBOSE_LEVEL = max(0, min(3, int(level)))


def verbose_level() -> int:
    """Return the process-wide CLI verbosity level."""
    return _VERBOSE_LEVEL


def is_verbose() -> bool:
    """Return whether detail output is enabled."""
    return _VERBOSE_LEVEL >= 2


# Console gating is OFF until the CLI turns it on (the `-v` callback calls
# `set_console_gating(True)`), so library callers keep their full output.
_GATE_ACTIVE: bool = False


def set_console_gating(value: bool) -> None:
    """Enable/disable the console verbosity gate."""
    global _GATE_ACTIVE
    _GATE_ACTIVE = bool(value)


def is_console_gating() -> bool:
    """True iff the console verbosity gate is currently engaged."""
    return _GATE_ACTIVE


# Base directory for relative path display (set by the CLI to the working directory).
_base_dir: Path | None = None
_last_was_blank = [False]


def set_base_dir(path: Path | str | None) -> None:
    """Set the base directory for relative path display."""
    global _base_dir
    _base_dir = Path(path).resolve() if path else None


def _wants_blank_before(first_visible: str) -> bool:
    return first_visible.startswith("[time]")


def echo(message=None, *, err: bool = False, raw_path: bool = False) -> None:
    """``click.echo`` with the console rules of the pdb2reaction CLI.

    ``-v 0`` is silent (errors and warnings too), absolute paths under the base
    directory are shortened unless ``raw_path``, a ``[time]`` line gets a blank
    line before it, and consecutive blank lines are suppressed.
    """
    is_blank = (message is None or (isinstance(message, str) and message.strip() == ""))
    if _GATE_ACTIVE and verbose_level() <= 0:
        return
    if not raw_path and message is not None and _base_dir is not None and isinstance(message, str):
        bd = str(_base_dir)
        if bd in message and bd != "/":
            # Whole path components only: /work/job_out is not under /work/job.
            message = re.sub(
                r"(?<![\w.\-])" + re.escape(bd) + r"(/|(?![\w.\-]))",
                lambda match: "" if match.group(1) == "/" else ".",
                message,
            )
    if isinstance(message, str):
        first_visible = next((line.strip() for line in message.splitlines() if line.strip()), "")
        if (
            not _last_was_blank[0]
            and not message.startswith("\n")
            and _wants_blank_before(first_visible)
        ):
            message = "\n" + message
    # Suppress consecutive blank lines
    if isinstance(message, str) and _last_was_blank[0] and message.startswith("\n"):
        message = message.lstrip("\n")
    if is_blank and _last_was_blank[0]:
        return
    ends_with_nl = isinstance(message, str) and message.endswith("\n")
    _last_was_blank[0] = is_blank or ends_with_nl
    click.echo(message, err=err)


_DEFAULT_FORMAT = "%(asctime)s [%(levelname)s] %(name)s: %(message)s"
_VERBOSE_TO_LEVEL = {
    0: logging.WARNING,
    1: logging.INFO,
    2: logging.DEBUG,
}


def setup_logging(verbose: int = 0) -> None:
    """Configure stdlib logging from a numeric verbosity level. Idempotent."""
    level = _VERBOSE_TO_LEVEL.get(min(verbose, 2), logging.DEBUG)
    root = logging.getLogger()
    for h in list(root.handlers):
        root.removeHandler(h)
    handler = logging.StreamHandler(stream=sys.stderr)
    handler.setFormatter(logging.Formatter(_DEFAULT_FORMAT))
    handler.setLevel(level)
    root.addHandler(handler)
    root.setLevel(level)
