"""Helpers from pdb2reaction ``core.utils`` used by the extraction workflow and its CLI.

Also holds the parts of ``core.result_commit`` and ``cli.completion`` that
``--out-json`` needs.
"""

from __future__ import annotations

import json
import math
import os
import stat
import sys
import tempfile
import time
from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import click

from pdb2pocket.charge import _format_echo_message
from pdb2pocket.output import echo, is_console_gating, verbose_level
from pdb2pocket.structure_formats import (
    CIF_SUFFIXES,
    CoordinateTemplate,
    cleanup_normalized_structure,
    coordinate_template_for,
    is_cif_path,
    normalize_structure_to_pdb,
    pdb_requires_normalization,
)


def _echo_info(msg: str, *args: Any, level: int = 2) -> None:
    # Console output mapped to the unified `-v` gate by tier:
    #   level 1 = milestone (atom counts, net/total charge, output path)
    #   level 2 = detail [default] (options, per-residue/per-resname, context)
    #   level 3 = debug (terminal-cap charge corrections, etc.)
    if is_console_gating():
        _lvl = verbose_level()
        if _lvl <= 0:
            return
        required = 1 if level <= 1 else (2 if level == 2 else 3)
        if _lvl < required:
            return
    rendered = _format_echo_message(msg, *args)
    echo(rendered)


def log_charge_summary(prefix: str,
                       summary: Dict[str, Any]):
    """
    Emit concise charge summary logs.
    """
    total = summary["total_charge"]
    protein = summary["protein_charge"]
    ligand = summary.get("ligand_total_charge", 0.0)
    ion_list: List[Tuple[str, float]] = summary.get("ion_charges", [])
    ion_total = summary.get("ion_total_charge", sum(q for _, q in ion_list))
    unk_map: Dict[str, float] = summary.get("unknown_residue_charges", {}) or {}

    if unk_map:
        items = ", ".join(f"{res}: {q:g}" for res, q in sorted(unk_map.items()))
        _echo_info("%s Per-resname ligand charges: %s", prefix, items)
    else:
        _echo_info("%s Per-resname ligand charges: (none)", prefix)

    _echo_info("%s Net protein charge: %+g", prefix, protein, level=1)
    _echo_info("%s Net ligand charge: %+g", prefix, ligand, level=1)
    if ion_list:
        _echo_info("%s Ion charges (each):", prefix)
        for tag, q in ion_list:
            _echo_info("  %s  ->  %+g", tag, q)
        _echo_info("%s Net ion charge: %+g", prefix, ion_total)
    else:
        _echo_info("%s Ion charges: (none)", prefix)
    _echo_info("%s Total active site model charge: %+g", prefix, total, level=1)
    for _rn, _rs, _dq in summary.get("terminal_corrections", []):
        _lbl = "C-terminal carboxylate" if _dq < 0 else "N-terminal ammonium"
        _echo_info("%s   %s %s %s: %+d", prefix, _lbl, _rn, _rs, _dq, level=3)


def format_elapsed(prefix: str, start_time: float, end_time: Optional[float] = None) -> str:
    """Return a formatted elapsed-time string with the provided ``prefix`` label."""
    elapsed = max(0.0, (end_time if end_time is not None else time.perf_counter()) - start_time)
    hours, rem = divmod(elapsed, 3600)
    minutes, seconds = divmod(rem, 60)
    return f"{prefix}: {int(hours):02d}:{int(minutes):02d}:{seconds:06.3f}"


def collect_option_values(argv: Sequence[str], names: Sequence[str]) -> List[str]:
    """
    Collect a variadic option's values in raw occurrence order.

    Supports grouped/repeated spellings plus Click's ``--long=value`` and
    attached-short ``-ivalue`` forms.  This is used only by the compatibility
    commands whose public grammar historically allowed ``-i A B C``.
    """
    vals: List[str] = []
    names_set = set(names)
    long_names = tuple(name for name in names_set if name.startswith("--"))
    short_names = tuple(
        name for name in names_set if name.startswith("-") and not name.startswith("--")
    )
    i = 0
    while i < len(argv):
        tok = argv[i]
        matched = tok in names_set
        inline: Optional[str] = None
        if not matched:
            for name in long_names:
                if tok.startswith(name + "="):
                    matched = True
                    inline = tok.split("=", 1)[1]
                    break
        if not matched:
            for name in short_names:
                if tok.startswith(name) and tok != name:
                    matched = True
                    inline = tok[len(name):]
                    break
        if not matched:
            i += 1
            continue
        if inline is not None:
            vals.append(inline)
        i += 1
        while i < len(argv) and not argv[i].startswith("-"):
            vals.append(argv[i])
            i += 1
    return vals


def current_cli_args(ctx: Optional[click.Context] = None) -> List[str]:
    """Return normalized arguments for the current top-level CLI invocation."""
    if ctx is None:
        ctx = click.get_current_context(silent=True)
    if ctx is not None:
        recorded = ctx.meta.get("pdb2pocket.cli.raw_args")
        if recorded is not None:
            return [str(value) for value in recorded]
    return list(sys.argv[1:])


def reject_option_like_extra_args(
    extra_args: Sequence[str],
    *,
    allowed_options: Sequence[str] = (),
    allowed_values: Sequence[str] = (),
    consumed_values: Sequence[Any] = (),
) -> None:
    """Reject residual tokens not claimed by a legacy variadic option.

    A few public commands accept the historical ``-i A B`` spelling by
    enabling Click's ``allow_extra_args`` mode.  That mode must not turn an
    option typo or unrelated bare token into a successful no-op, so only
    values recovered from a declared variadic option are allowed through.
    """
    allowed = frozenset(str(value) for value in allowed_options)
    remaining = Counter(str(value) for value in allowed_values)
    for raw in consumed_values:
        value = str(raw)
        if remaining[value] > 0:
            remaining[value] -= 1
    for raw in extra_args:
        value = str(raw)
        if remaining[value] > 0:
            remaining[value] -= 1
            continue
        if value.startswith("-") and value not in allowed:
            raise click.UsageError(f"No such option: {value}")
        if value not in allowed:
            raise click.UsageError(f"Unexpected extra argument: {value}")


@dataclass
class PreparedInputStructure:
    source_path: Path
    geom_path: Path
    original_path: Optional[Path] = None
    structure_template: Optional[CoordinateTemplate] = None
    _normalized_structures: List[Tuple[Path, Path]] = field(default_factory=list)

    @property
    def is_cif(self) -> bool:
        return bool(
            self.original_path is not None
            and self.original_path.suffix.lower() in CIF_SUFFIXES
        )

    @property
    def display_path(self) -> Path:
        return self.original_path or self.source_path

    def cleanup(self) -> None:
        for internal_path, tmp_dir in self._normalized_structures:
            cleanup_normalized_structure(internal_path, tmp_dir)
        self._normalized_structures.clear()

    def __enter__(self) -> "PreparedInputStructure":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.cleanup()

    def __del__(self) -> None:
        # Best-effort safety net for callers that miss explicit/context-manager
        # cleanup; interpreter shutdown does not guarantee finalizer timing.
        try:
            self.cleanup()
        except Exception:
            pass


def prepare_input_structure(path: Path) -> PreparedInputStructure:
    path = Path(path)
    suffix = path.suffix.lower()
    registered_template = coordinate_template_for(path)
    if registered_template is not None:
        return PreparedInputStructure(
            source_path=path,
            geom_path=path,
            original_path=registered_template.source_path,
            structure_template=registered_template,
        )
    if is_cif_path(path) or (suffix == ".pdb" and pdb_requires_normalization(path)):
        internal, structure_template, tmp_dir = normalize_structure_to_pdb(path)
        return PreparedInputStructure(
            source_path=internal,
            geom_path=internal,
            original_path=path.resolve(),
            structure_template=structure_template,
            _normalized_structures=[(internal, tmp_dir)],
        )
    return PreparedInputStructure(source_path=path, geom_path=path, original_path=path)


def lossless_int(value: Any, label: str) -> int:
    """Convert a configured scalar to an integer without changing its value.

    Plain ``int(...)`` silently truncates a fractional electron count and maps
    ``True``/``False`` onto 1/0, so a configured electronic state could differ
    from the one the user wrote.  Integer-valued decimal syntax such as ``-1.0``
    stays accepted.  Extractor-derived charges keep their own rounding path.
    """
    if isinstance(value, bool):
        raise click.BadParameter(f"{label} must be an integer, got {value!r}.")
    if isinstance(value, int):
        return int(value)
    number: Optional[float] = None
    if isinstance(value, float):
        number = float(value)
    elif isinstance(value, str):
        text = value.strip()
        try:
            return int(text, 10)
        except ValueError:
            try:
                number = float(text)
            except ValueError:
                number = None
    if number is None or not math.isfinite(number) or not number.is_integer():
        raise click.BadParameter(f"{label} must be an integer, got {value!r}.")
    return int(number)


# ---------- result.json (--out-json) ----------

EXECUTION_STATUS_VALUES = ("completed", "failed")
SCIENTIFIC_STATUS_VALUES = ("success", "partial", "failed")


def result_fields(data, *, command=None):
    """Keep execution and scientific outcomes distinct from engine diagnostics."""
    result = dict(data)
    terminal = result.pop("status", None)
    result.pop("status_reasons", None)
    execution = result.get("execution_status")
    if execution is None:
        execution = "failed" if terminal == "error" or result.get("error_type") else "completed"
    scientific = result.get("scientific_status")
    if scientific is None:
        if terminal in {"success", "partial", "failed"}:
            scientific = terminal
        elif terminal in {"ok", "completed", "converged"}:
            scientific = "success"
        else:
            scientific = "failed"
    if execution not in EXECUTION_STATUS_VALUES:
        raise ValueError(f"Invalid execution_status: {execution!r}")
    if scientific not in SCIENTIFIC_STATUS_VALUES:
        raise ValueError(f"Invalid scientific_status: {scientific!r}")
    result["execution_status"] = execution
    result["scientific_status"] = scientific
    return result


def _collect_environment_info() -> dict:
    """Collect compute environment info (CPU, RAM)."""
    import platform
    env: dict = {}
    try:
        # CPU model
        cpu_info = platform.processor()
        if not cpu_info or cpu_info == "x86_64":
            try:
                with open("/proc/cpuinfo") as f:
                    for line in f:
                        if "model name" in line:
                            cpu_info = line.split(":")[1].strip()
                            break
            except Exception:
                pass
        env["cpu"] = cpu_info or "unknown"
        env["n_cpus"] = os.cpu_count()
        # RAM
        try:
            import psutil
            env["ram_gb"] = round(psutil.virtual_memory().total / 1e9, 1)
        except ImportError:
            pass
    except Exception:
        pass
    return env


RESULT_JSON_SCHEMA_VERSION = "4.0"


class ResultCommitError(OSError):
    """Raised when serialization, staging, or publication cannot complete."""

    def __init__(self, phase: str, path: Path, cause: BaseException) -> None:
        self.phase = str(phase)
        self.path = Path(path)
        self.cause = cause
        super().__init__(f"result commit failed during {self.phase} for {self.path}: {cause}")


def serialize_json_bytes(payload: Mapping[str, Any]) -> bytes:
    """Serialize one immutable JSON payload using the legacy public format."""

    return json.dumps(
        payload,
        indent=2,
        ensure_ascii=False,
        allow_nan=False,
    ).encode("utf-8")


def stage_exact(path: Path, payload: bytes) -> Path:
    """Write and fsync *payload* to a temporary sibling of *path*."""

    destination = Path(path)
    staged: Path | None = None
    try:
        destination.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            mode="wb",
            prefix=f".{destination.name}.",
            suffix=".tmp",
            dir=destination.parent,
            delete=False,
        ) as handle:
            staged = Path(handle.name)
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        if destination.exists():
            mode = stat.S_IMODE(destination.stat().st_mode)
        else:
            current_umask = os.umask(0)
            os.umask(current_umask)
            mode = 0o666 & ~current_umask
        os.chmod(staged, mode)
        return staged
    except Exception as exc:
        if staged is not None:
            try:
                staged.unlink(missing_ok=True)
            except OSError:
                pass
        if isinstance(exc, ResultCommitError):
            raise
        raise ResultCommitError("stage", destination, exc) from exc


def commit_exact(
    primary: Path,
    payload: bytes,
    *,
    mirrors: Sequence[Path] = (),
) -> Path:
    """Atomically publish exact bytes to mirrors first and primary last."""

    primary = Path(primary)
    destinations: list[Path] = []
    for item in mirrors:
        destination = Path(item)
        if destination != primary and destination not in destinations:
            destinations.append(destination)
    destinations.append(primary)

    staged: dict[Path, Path] = {}
    try:
        for destination in destinations:
            try:
                staged[destination] = stage_exact(destination, payload)
            except Exception as exc:
                if isinstance(exc, ResultCommitError):
                    raise
                raise ResultCommitError("stage", destination, exc) from exc
        for destination in destinations:
            try:
                os.replace(staged[destination], destination)
            except Exception as exc:
                if isinstance(exc, ResultCommitError):
                    raise
                raise ResultCommitError("replace", destination, exc) from exc
        return primary
    finally:
        for staged_path in staged.values():
            try:
                staged_path.unlink(missing_ok=True)
            except OSError:
                pass


def commit_json(
    primary: Path,
    payload: Mapping[str, Any],
    *,
    mirrors: Sequence[Path] = (),
) -> Path:
    """Serialize once, then publish the identical bytes to every destination."""

    try:
        serialized = serialize_json_bytes(payload)
    except Exception as exc:
        if isinstance(exc, ResultCommitError):
            raise
        raise ResultCommitError("serialize", Path(primary), exc) from exc
    return commit_exact(Path(primary), serialized, mirrors=mirrors)


def write_result_json(
    out_dir: Path,
    data: dict,
    *,
    command: str,
    elapsed_seconds: Optional[float] = None,
    filename: str = "result.json",
    also_write_summary_json: bool = True,
) -> Path:
    """Write a machine-readable result.json for a subcommand.

    The ``data`` dict is augmented with common envelope fields
    (``command``, ``pdb2pocket_version``, ``schema_version``,
    ``execution_status`` / ``scientific_status``, ``elapsed_seconds``, ``environment``) and
    serialized as indented JSON, mirrored to ``summary.json`` when
    ``also_write_summary_json`` is True.
    """
    from pdb2pocket import __version__

    data = dict(data)
    data.setdefault("command", command)
    data.setdefault("pdb2pocket_version", __version__)
    data.setdefault("schema_version", RESULT_JSON_SCHEMA_VERSION)
    data = result_fields(data, command=command)
    if elapsed_seconds is not None:
        data["elapsed_seconds"] = round(elapsed_seconds, 3)
    data.setdefault("environment", _collect_environment_info())

    # Convert non-serializable objects for json.dump
    def _to_json(obj):
        if isinstance(obj, Path):
            return str(obj)
        if isinstance(obj, dict):
            return {k: _to_json(v) for k, v in obj.items()}
        if isinstance(obj, (list, tuple)):
            return [_to_json(i) for i in obj]
        if isinstance(obj, float) and not math.isfinite(obj):
            return None
        # numpy scalar / array
        try:
            import numpy as _np
            if isinstance(obj, _np.generic):
                return _to_json(obj.item())
            if isinstance(obj, _np.ndarray):
                return _to_json(obj.tolist())
        except ImportError:
            pass
        return obj

    data = _to_json(data)

    dest = Path(out_dir) / filename
    mirrors: tuple[Path, ...] = ()
    if also_write_summary_json and Path(filename).name != "summary.json":
        mirrors = (Path(out_dir) / "summary.json",)
    return commit_json(dest, data, mirrors=mirrors)
