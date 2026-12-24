"""Command-line plumbing that ``pdb2reaction extract`` gets from the pdb2reaction CLI.

Ported from pdb2reaction ``cli/app.py`` (``-v/--verbose`` and the start header),
``cli/help_pages.py`` (``--help-advanced``), ``cli/bool_compat.py`` (legacy
``--flag true|false`` values and case-insensitive long options) and
``cli/default_group.py`` (per-invocation resets), for one command.
"""

from __future__ import annotations

from pathlib import Path
import shlex
import sys

import click

from pdb2pocket import __version__
from pdb2pocket.output import (
    echo,
    set_base_dir,
    set_console_gating,
    set_verbose_level,
    setup_logging,
    verbose_level,
)

_PROG_NAME = "pdb2pocket"
_CONSOLE_SCRIPT_NAMES = {_PROG_NAME}

# Options shown by `-h`; `--help-advanced` shows all of them.
PRIMARY_HELP_OPTIONS = frozenset(
    {
        "-i",
        "--input",
        "-c",
        "--center",
        "-o",
        "--output",
        "--selection",
        "--max-atoms",
        "--min-atoms",
        "-r",
        "--radius",
        "--selected-resn",
        "-l",
        "--ligand-charge",
        "--help-advanced",
        "--version",
    }
)


# ---------- start header (cli/app.py) ----------

def _command_argv(argv: list[str]) -> list[str]:
    if not argv:
        return []
    argv0_name = Path(argv[0]).name
    if argv0_name == "__main__.py":
        return [sys.executable, "-m", _PROG_NAME, *argv[1:]]
    if argv0_name in _CONSOLE_SCRIPT_NAMES:
        return [argv0_name, *argv[1:]]
    return list(argv)


def _quoted_argv(argv: list[str]) -> str:
    """Return a shell-safe representation of the executed argv."""
    return shlex.join([str(arg) for arg in _command_argv(argv)])


def _has_help_or_version_request(argv: list[str]) -> bool:
    return any(arg in {"-h", "--help", "--version", "--help-advanced"} for arg in argv[1:])


def _emit_start_header(ctx: click.Context) -> None:
    # The arguments of this invocation, with option names normalized (--HELP is
    # --help); also right when cli.main() is called from Python.
    raw_args = ctx.meta.get("pdb2pocket.cli.raw_args")
    args = list(raw_args) if raw_args is not None else sys.argv[1:]
    if _has_help_or_version_request([_PROG_NAME, *args]):
        return
    echo(f"{_PROG_NAME} ver. {__version__}\n")
    if verbose_level() >= 2:
        argv = sys.argv
        argv0 = Path(sys.argv[0]) if sys.argv else Path()
        ours = argv0.name in _CONSOLE_SCRIPT_NAMES or (
            argv0.name == "__main__.py" and argv0.parent.name == _PROG_NAME
        )
        if raw_args is not None and not ours:
            argv = [_PROG_NAME, *args]
        echo(f"[command] {_quoted_argv(argv)}", raw_path=True)
    echo("")


# ---------- -v/--verbose (cli/app.py) ----------

def _verbose_callback(ctx: click.Context, param: click.Parameter, value: int) -> int:
    # Sets the level, enables the console gate, and emits the start header.
    set_verbose_level(value)
    set_console_gating(True)
    if value >= 3:
        setup_logging(value)
    _emit_start_header(ctx)
    return value


def _verbose_help() -> str:
    level2 = "detailed step logging and output paths"
    return (
        "Console verbosity 0-3 (default 2). 0=silent; 1=milestones only; "
        f"2=+{level2}; "
        "3=everything (full config blocks, per-file paths, DEBUG logging)."
    )


def _ensure_verbose_option(command: click.Command) -> click.Command:
    """Attach the `-v/--verbose LEVEL` control when absent."""
    if any(
        isinstance(param, click.Option)
        and ("--verbose" in param.opts or "-v" in param.opts)
        for param in command.params
    ):
        return command

    option = click.Option(
        ["-v", "--verbose"],
        type=click.IntRange(0, 3),
        default=2,
        metavar="LEVEL",
        is_eager=True,
        expose_value=False,
        callback=_verbose_callback,
        help=_verbose_help(),
    )
    command.params.insert(0, option)
    return command


# ---------- --help-advanced (cli/help_pages.py) ----------

def _show_advanced_subcommand_help(
    ctx: click.Context, _param: click.Parameter, value: bool
) -> None:
    """Print help with advanced options and exit."""
    if not value or ctx.resilient_parsing:
        return

    hidden = getattr(ctx.command, "_advanced_hidden_options", ())
    restored: list[click.Option] = []
    for opt in hidden:
        if opt.hidden:
            opt.hidden = False
            restored.append(opt)
    try:
        set_console_gating(False)  # help prints in full, also after -v 0
        echo(ctx.command.get_help(ctx))
    finally:
        for opt in restored:
            opt.hidden = True
    ctx.exit()


def _ensure_help_advanced_option(command: click.Command) -> click.Command:
    """Attach --help-advanced when absent."""
    if any(
        isinstance(param, click.Option) and "--help-advanced" in param.opts
        for param in command.params
    ):
        return command

    option = click.Option(
        ["--help-advanced"],
        is_flag=True,
        is_eager=True,
        expose_value=False,
        callback=_show_advanced_subcommand_help,
        help="Show all options (including advanced settings) and exit.",
    )
    command.params.insert(0, option)
    return command


def _hide_advanced_options(
    command: click.Command,
    primary_options: frozenset[str] | None,
) -> click.Command:
    """Hide every non-primary option from default ``--help`` (once)."""
    if hasattr(command, "_advanced_hidden_options"):
        return command
    if not primary_options:
        return command

    hidden_options: list[click.Option] = []
    for param in command.params:
        if not isinstance(param, click.Option):
            continue
        names = set(param.opts + param.secondary_opts)
        if names & primary_options:
            continue
        if param.hidden:
            continue
        param.hidden = True
        hidden_options.append(param)

    setattr(command, "_advanced_hidden_options", tuple(hidden_options))
    return command


def configure_cli(command: click.Command) -> click.Command:
    """Add --help-advanced, hide advanced options from -h, then add -v (kept visible)."""
    command = _ensure_help_advanced_option(command)
    command = _hide_advanced_options(command, PRIMARY_HELP_OPTIONS)
    return _ensure_verbose_option(command)


# ---------- bool compatibility (cli/bool_compat.py) ----------

_BOOL_TRUE_LITERALS = {"1", "true", "t", "yes", "y", "on"}
_BOOL_FALSE_LITERALS = {"0", "false", "f", "no", "n", "off"}


def normalize_argv_option_names(args: list[str]) -> list[str]:
    """Lowercase long option names, leaving values unchanged.

    ``--Add-LinkH`` → ``--add-linkh``
    ``--include-H2O=True`` → ``--include-h2o=True``
    Short flags (``-v``) and positional arguments are passed through unchanged.
    """
    result: list[str] = []
    for index, token in enumerate(args):
        if token == "--":
            result.extend(args[index:])
            break
        if token.startswith("--"):
            name, sep, value = token.partition("=")
            result.append(name.lower() + sep + value)
        else:
            result.append(token)
    return result


def _parse_bool_literal(raw: str) -> bool | None:
    token = raw.strip().lower()
    if token in _BOOL_TRUE_LITERALS:
        return True
    if token in _BOOL_FALSE_LITERALS:
        return False
    return None


def _toggle_negative_name(
    command: str,
    positive_name: str,
    toggle_negative_aliases: dict[str, dict[str, str]],
) -> str:
    aliases = toggle_negative_aliases.get(command)
    if aliases and positive_name in aliases:
        return aliases[positive_name]
    return f"--no-{positive_name[2:]}"


def _read_bool_literal(
    args: list[str], index: int, sep: str, inline_value: str
) -> tuple[bool | None, int, bool]:
    """Return (parsed_bool, next_index, explicit_literal_used)."""
    if sep:
        return _parse_bool_literal(inline_value), index + 1, True
    if index + 1 < len(args):
        parsed_next = _parse_bool_literal(args[index + 1])
        if parsed_next is not None:
            return parsed_next, index + 2, True
    return None, index + 1, False


def _build_negative_to_positive_toggle_map(
    toggle_options: frozenset[str],
    toggle_negative_aliases: dict[str, dict[str, str]],
    command: str,
) -> dict[str, str]:
    negative_to_positive: dict[str, str] = {}
    for positive_name in toggle_options:
        if not positive_name.startswith("--"):
            continue
        canonical_negative = _toggle_negative_name(
            command, positive_name, toggle_negative_aliases
        )
        negative_to_positive[canonical_negative] = positive_name
        synthetic_no_name = f"--no-{positive_name[2:]}"
        negative_to_positive.setdefault(synthetic_no_name, positive_name)
    return negative_to_positive


def _build_negative_to_positive_single_flag_map(
    single_flag_options: frozenset[str],
) -> dict[str, str]:
    negative_to_positive: dict[str, str] = {}
    for positive_name in single_flag_options:
        if not positive_name.startswith("--"):
            continue
        negative_to_positive[f"--no-{positive_name[2:]}"] = positive_name
    return negative_to_positive


def normalize_bool_argv(
    args: list[str],
    bool_value_options_by_command: dict[str, frozenset[str]],
    bool_toggle_options_by_command: dict[str, frozenset[str]],
    toggle_negative_aliases: dict[str, dict[str, str]],
    bool_single_flag_options_by_command: dict[str, frozenset[str]] | None = None,
) -> tuple[list[str], bool]:
    """Normalize CLI argv booleans and return (normalized_args, legacy_syntax_used)."""
    if not args:
        return args, False

    command = args[0]
    bool_value_options = bool_value_options_by_command.get(command, frozenset())
    bool_toggle_options = bool_toggle_options_by_command.get(command, frozenset())
    bool_single_flag_options = (
        bool_single_flag_options_by_command or {}
    ).get(command, frozenset())

    if not bool_value_options and not bool_toggle_options and not bool_single_flag_options:
        return args, False

    toggle_negative_to_positive = _build_negative_to_positive_toggle_map(
        bool_toggle_options, toggle_negative_aliases, command
    )
    single_negative_to_positive = _build_negative_to_positive_single_flag_map(
        bool_single_flag_options
    )

    normalized: list[str] = [command]
    legacy_used = False
    i = 1
    while i < len(args):
        token = args[i]

        if token == "--":
            normalized.extend(args[i:])
            break

        if not token.startswith("--"):
            normalized.append(token)
            i += 1
            continue

        name, sep, inline_value = token.partition("=")

        if name in toggle_negative_to_positive:
            positive_name = toggle_negative_to_positive[name]
            canonical_negative = _toggle_negative_name(
                command, positive_name, toggle_negative_aliases
            )
            parsed, next_i, explicit_literal = _read_bool_literal(
                args, i, sep, inline_value
            )
            if explicit_literal:
                if parsed is None:
                    normalized.append(token)
                else:
                    legacy_used = True
                    normalized.append(canonical_negative if parsed else positive_name)
                i = next_i
                continue

            normalized.append(canonical_negative)
            i += 1
            continue

        if name in single_negative_to_positive:
            positive_name = single_negative_to_positive[name]
            parsed, next_i, explicit_literal = _read_bool_literal(
                args, i, sep, inline_value
            )
            if explicit_literal:
                if parsed is None:
                    normalized.append(token)
                else:
                    legacy_used = True
                    if not parsed:
                        # `--no-FLAG False` (legacy "keep FLAG on")
                        # -> emit the positive name Click registered.
                        normalized.append(positive_name)
                    # `--no-FLAG True` (legacy "turn FLAG off") is a no-op
                    # for single-flag bools: emitting the synthetic
                    # negative name would trigger "no such option" since
                    # Click only knows the positive form.
                i = next_i
                continue

            i += 1
            continue

        if name.startswith("--no-"):
            positive_name = "--" + name[5:]
            if sep == "" and positive_name in bool_value_options:
                normalized.extend([positive_name, "False"])
                i += 1
                continue
            normalized.append(token)
            i += 1
            continue

        if name in bool_value_options:
            parsed, next_i, explicit_literal = _read_bool_literal(args, i, sep, inline_value)
            if explicit_literal:
                if parsed is not None:
                    legacy_used = True
                    normalized.extend([name, "True" if parsed else "False"])
                else:
                    normalized.append(token)
                i = next_i
                continue

            normalized.extend([name, "True"])
            i += 1
            continue

        if name in bool_toggle_options:
            parsed, next_i, explicit_literal = _read_bool_literal(args, i, sep, inline_value)
            if explicit_literal:
                if parsed is not None:
                    legacy_used = True
                    normalized.append(
                        name if parsed else _toggle_negative_name(
                            command, name, toggle_negative_aliases
                        )
                    )
                else:
                    normalized.append(token)
                i = next_i
                continue

            normalized.append(name)
            i += 1
            continue

        if name in bool_single_flag_options:
            parsed, next_i, explicit_literal = _read_bool_literal(args, i, sep, inline_value)
            if explicit_literal:
                if parsed is not None:
                    legacy_used = True
                    if parsed:
                        normalized.append(name)
                else:
                    normalized.append(token)
                i = next_i
                continue

            normalized.append(name)
            i += 1
            continue

        normalized.append(token)
        i += 1

    return normalized, legacy_used


# ---------- the command class (cli/default_group.py) ----------

class ExtractCommand(click.Command):
    """Click command with the argv handling that DefaultGroup gives `pdb2reaction extract`."""

    def _resolve_bool_options(
        self,
    ) -> tuple[frozenset[str], frozenset[str], dict[str, str], frozenset[str]]:
        bool_value_options: set[str] = set()
        bool_toggle_options: set[str] = set()
        bool_toggle_negative_aliases: dict[str, str] = {}
        bool_single_flag_options: set[str] = set()
        for param in self.params:
            if not isinstance(param, click.Option):
                continue
            positive_long_names = tuple(name for name in param.opts if name.startswith("--"))
            if not positive_long_names:
                continue
            negative_long_names = tuple(
                name for name in param.secondary_opts if name.startswith("--")
            )
            if param.is_bool_flag:
                if negative_long_names:
                    bool_toggle_options.update(positive_long_names)
                    first_negative = negative_long_names[0]
                    for index, positive_name in enumerate(positive_long_names):
                        negative_name = (
                            negative_long_names[index]
                            if index < len(negative_long_names)
                            else first_negative
                        )
                        bool_toggle_negative_aliases.setdefault(positive_name, negative_name)
                else:
                    bool_single_flag_options.update(positive_long_names)
                continue
            if isinstance(param.type, click.types.BoolParamType):
                bool_value_options.update(positive_long_names)
        return (
            frozenset(bool_value_options),
            frozenset(bool_toggle_options),
            bool_toggle_negative_aliases,
            frozenset(bool_single_flag_options),
        )

    def invoke(self, ctx: click.Context):
        try:
            return super().invoke(ctx)
        finally:
            # Calls to extract_api in the same process print in full again.
            set_console_gating(False)
            set_base_dir(None)

    def parse_args(self, ctx: click.Context, args: list[str]) -> list[str]:
        # Each invocation starts with the console gate OFF; the eager -v
        # callback turns it back ON during super().parse_args() below.
        set_console_gating(False)
        if not ctx.resilient_parsing:
            set_base_dir(Path.cwd())
        args = normalize_argv_option_names(list(args))
        command = self.name or _PROG_NAME
        value_opts, toggle_opts, negative_aliases, single_flags = self._resolve_bool_options()
        normalized, _ = normalize_bool_argv(
            [command, *args],
            {command: value_opts},
            {command: toggle_opts},
            {command: negative_aliases},
            {command: single_flags},
        )
        args = normalized[1:]
        ctx.meta["pdb2pocket.cli.raw_args"] = tuple(args)
        try:
            result = super().parse_args(ctx, args)
        except BaseException:  # --help, --version or a wrong option: no invoke() follows
            set_console_gating(False)
            set_base_dir(None)
            raise
        # A help request must render in full.
        if any(a in ("-h", "--help", "--version", "--help-advanced") for a in args):
            set_console_gating(False)
        return result
