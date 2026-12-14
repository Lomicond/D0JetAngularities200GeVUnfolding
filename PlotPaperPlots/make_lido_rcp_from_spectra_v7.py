#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compute Ncoll-scaled R_CP from LIDO per-event spectra.

Compatible with both LIDO input layouts:

1) Old layout: one file per centrality containing several observables

    BASE/0-10/merged_R_0.4_jet-angularities.dat
    BASE/10-40/merged_R_0.4_jet-angularities.dat
    BASE/40-80/merged_R_0.4_jet-angularities.dat

2) New layout: one file per centrality and per observable

    BASE/0-10/merged_R_0.4_lambda-0d5.dat
    BASE/0-10/merged_R_0.4_lambda-1d0.dat
    BASE/0-10/merged_R_0.4_lambda-1d5.dat
    BASE/0-10/merged_R_0.4_lambda-2d0.dat
    BASE/0-10/merged_R_0.4_lambda-3d0.dat
    BASE/0-10/merged_R_0.4_sqrt-lambda-0-2.dat
    BASE/0-10/merged_R_0.4_jet-spectra.dat
    BASE/0-10/merged_R_0.4_jet-z.dat
    ... same for 10-40 and 40-80

The script reads the column header from each file, for example

    # lambda lambda_0d5_1 lambda_0d5_1_stat

and uses the non-stat columns after the first column as observables.

Definition used:

    R_CP(A/B) = (Y_A / Ncoll_A) / (Y_B / Ncoll_B)
              = (Y_A / Y_B) * (Ncoll_B / Ncoll_A)

Uncertainty propagation assumes numerator and denominator statistical
uncertainties are uncorrelated:

    sigma^2 = (factor / Y_B * sigma_A)^2
            + (factor * Y_A / Y_B^2 * sigma_B)^2,

where factor = Ncoll_B / Ncoll_A.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

try:
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
except ImportError as exc:
    raise SystemExit(
        "ERROR: matplotlib is required for plotting. Try e.g. `python3 -m pip install matplotlib`."
    ) from exc


CENTRALITIES = ("0-10", "10-40", "40-80")

# Use real Ncoll values if the spectra are per-event yields and you want Ncoll-scaled R_CP.
# If Lin's files are already scaled/normalized in a way where you only want central/peripheral
# yield ratios, keep these as 1.
# NCOLL = {
#     "0-10": 952.0,
#     "10-40": 397.0,
#     "40-80": 58.0,
# }
NCOLL = {
    "0-10": 1.0,
    "10-40": 1.0,
    "40-80": 1.0,
}

RATIO_PAIRS = (
    ("0-10", "10-40"),
    ("0-10", "40-80"),
    ("10-40", "40-80"),
)

PRETTY_LABELS = {
    "lambda_0d5_1": r"$\lambda_{0.5}^{1}$",
    "lambda_1d0_1": r"$\lambda_{1.0}^{1}$",
    "lambda_1d5_1": r"$\lambda_{1.5}^{1}$",
    "lambda_2d0_1": r"$\lambda_{2.0}^{1}$",
    "lambda_3d0_1": r"$\lambda_{3.0}^{1}$",
    "sqrt_lambda_0_2": r"$\sqrt{\lambda_{0}^{2}}$",
    "pT": r"$p_{T,\mathrm{Jet}}$",
    "z": r"$z_{\mathrm{Jet}}$",
}

# File-system-safe names for output files.
SAFE_NAME = {
    "lambda_0d5_1": "lambda0d5_1",
    "lambda_1d0_1": "lambda1d0_1",
    "lambda_1d5_1": "lambda1d5_1",
    "lambda_2d0_1": "lambda2d0_1",
    "lambda_3d0_1": "lambda3d0_1",
    "sqrt_lambda_0_2": "sqrt_lambda0_2",
    "pT": "pT",
    "z": "z",
}

# Names used inside the ROOT output file. These follow the older naming
# convention visible in ROOT browser snapshots, where lambda_alpha^1 did not
# carry the trailing "_1" in object names.
ROOT_OBSERVABLE_NAME = {
    "lambda_0d5_1": "lambda_0d5",
    "lambda_1d0_1": "lambda_1d0",
    "lambda_1d5_1": "lambda_1d5",
    "lambda_2d0_1": "lambda_2d0",
    "lambda_3d0_1": "lambda_3d0",
    "sqrt_lambda_0_2": "sqrt_lambda_0_2",
    "pT": "pT",
    "z": "z",
}

# Preferred histogram bin edges for the new LIDO angularity files. The .dat
# files contain bin centers only; for TH1D output the original bin edges are
# needed. If an observable is not listed here, the script falls back to an
# edge estimate from neighboring bin centers.
BIN_EDGES = {
    "lambda_1d0_1": [0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 1],
    "lambda_1d5_1": [0, 0.025, 0.05, 0.075, 0.1, 0.125, 0.15, 0.2, 0.3, 0.4, 1],
    "lambda_2d0_1": [0, 0.025, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4, 1],
    "lambda_3d0_1": [0, 0.0125, 0.025, 0.0375, 0.05, 0.075, 0.1, 0.15, 0.2, 1],
    "lambda_0d5_1": [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 1],
    "sqrt_lambda_0_2": [0, 0.3, 0.5, 0.65, 0.75, 0.85, 1.01],
}

# Default files for the new layout. This includes angularities and, if present, also jet pT and z.
DEFAULT_INPUT_GLOBS = (
    "merged_R_0.4_lambda-*.dat",
    "merged_R_0.4_sqrt-lambda-*.dat",
    "merged_R_0.4_jet-spectra.dat",
    "merged_R_0.4_jet-z.dat",
)

OLD_COMBINED_INPUT_NAME = "merged_R_0.4_jet-angularities.dat"


class SpectrumFile:
    def __init__(self, path: Path):
        self.path = path
        self.columns = self._read_columns()
        self.array = self._read_array()
        self.x_name = self.columns[0]
        self.x = self.array[:, 0]

        self.value_columns = [
            c for c in self.columns[1:] if not c.endswith("_stat")
        ]
        self.stat_columns = [f"{c}_stat" for c in self.value_columns]

        missing_stat = [c for c in self.stat_columns if c not in self.columns]
        if missing_stat:
            raise RuntimeError(
                f"In file {self.path}, missing stat columns: {', '.join(missing_stat)}"
            )

        # A rare but possible case is a header like
        #   # sqrt_lambda_0_2 sqrt_lambda_0_2 sqrt_lambda_0_2_stat
        # where the x-column and y-column have the same name. In a dict, the later
        # occurrence wins, which is exactly what we want for y(observable). The x array
        # is always stored separately from column 0.
        self.column_index = {name: i for i, name in enumerate(self.columns)}

    def _read_columns(self) -> List[str]:
        """Find the column header line.

        Accepted examples:
            # lambda lambda_0d5_1 lambda_0d5_1_stat
            # sqrt_lambda_0_2 sqrt_lambda_0_2 sqrt_lambda_0_2_stat

        Metadata lines starting with '#:' are ignored.
        """
        with self.path.open("r", encoding="utf-8") as f:
            for line in f:
                stripped = line.strip()
                if not stripped.startswith("#"):
                    continue

                content = stripped.lstrip("#").strip()
                if not content or content.startswith(":"):
                    continue

                tokens = content.split()
                if len(tokens) >= 3 and any(t.endswith("_stat") for t in tokens):
                    return tokens

        raise RuntimeError(f"Could not find a column header line in {self.path}")

    def _read_array(self) -> np.ndarray:
        arr = np.loadtxt(self.path, comments="#")
        if arr.ndim == 1:
            arr = arr.reshape(1, -1)
        if arr.shape[1] != len(self.columns):
            raise RuntimeError(
                f"Column mismatch in {self.path}: header has {len(self.columns)} columns, "
                f"data has {arr.shape[1]} columns."
            )
        return arr

    def y(self, observable: str) -> np.ndarray:
        return self.array[:, self.column_index[observable]]

    def stat(self, observable: str) -> np.ndarray:
        return self.array[:, self.column_index[f"{observable}_stat"]]


class SpectrumEntry:
    """A single observable view of a SpectrumFile.

    The observable name used in output can differ from the column name in the
    .dat file. This is useful for files such as merged_R_0.4_jet-z.dat, where
    different LIDO versions may call the value column differently, but the old
    ROOT-file convention expects the object suffix "z".
    """

    def __init__(self, spec: SpectrumFile, column_name: str, observable_name: str):
        self.spec = spec
        self.column_name = column_name
        self.observable_name = observable_name
        self.path = spec.path
        self.x_name = spec.x_name
        self.x = spec.x

    def y(self, observable: Optional[str] = None) -> np.ndarray:
        return self.spec.y(self.column_name)

    def stat(self, observable: Optional[str] = None) -> np.ndarray:
        return self.spec.stat(self.column_name)


def canonical_observable_name(path: Path, spec: SpectrumFile, column_name: str) -> str:
    """Return the output observable key used by plots/tables/ROOT objects."""
    name = path.name

    # The old ROOT file used object suffixes "pT" and "z". Keep that convention
    # even if the new input file uses a more verbose column name.
    if name.endswith("merged_R_0.4_jet-z.dat") and len(spec.value_columns) == 1:
        return "z"
    if name.endswith("merged_R_0.4_jet-spectra.dat") and len(spec.value_columns) == 1:
        return "pT"

    # Also catch simple headers like "# z z z_stat" or "# pT pT pT_stat".
    lowered = column_name.lower()
    if lowered in ("z", "z_jet", "jet_z"):
        return "z"
    if lowered in ("pt", "p_t", "jet_pt", "pt_jet", "p_{t,jet}"):
        return "pT"

    return column_name


def clean_filename(text: str) -> str:
    text = text.replace("/", "_over_")
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", text)


def pretty_observable(obs: str) -> str:
    return PRETTY_LABELS.get(obs, obs.replace("_", r"\_"))


def safe_observable(obs: str) -> str:
    return SAFE_NAME.get(obs, clean_filename(obs))


def root_observable(obs: str) -> str:
    return ROOT_OBSERVABLE_NAME.get(obs, clean_filename(obs))


def root_ratio(cent_num: str, cent_den: str) -> str:
    return f"{cent_num.replace('-', '_')}_over_{cent_den.replace('-', '_')}"


def root_centrality(cent: str) -> str:
    return cent.replace('-', '_')


def centrality_path(base_dir: Path, cent: str) -> Path:
    return base_dir / cent


def base_has_centrality_dirs(base_dir: Path) -> bool:
    """Check whether base_dir directly contains the expected centrality folders."""
    return all((base_dir / cent).is_dir() for cent in CENTRALITIES)


def resolve_base_dir(base_dir_arg: str) -> Path:
    """Resolve --base-dir, with a safety net for running from inside BASE.

    Typical layouts are either:
      1) run from the parent directory: --base-dir AuAu200-1.3
      2) run from inside AuAu200-1.3: --base-dir .

    If the user accidentally does case (2) but still passes
    --base-dir AuAu200-1.3, the naive path becomes
    AuAu200-1.3/AuAu200-1.3/0-10.  In that specific situation,
    use the current directory instead, if it contains 0-10/, 10-40/, 40-80/.
    """
    cwd = Path.cwd().resolve()
    raw = Path(base_dir_arg).expanduser()
    candidate = raw if raw.is_absolute() else (cwd / raw)
    candidate = candidate.resolve()

    if base_has_centrality_dirs(candidate):
        return candidate

    # Common accidental usage: current directory is already the base directory,
    # but --base-dir repeats its name.
    if base_has_centrality_dirs(cwd):
        if raw == Path('.') or raw.name == cwd.name or not candidate.exists():
            print(
                f"WARNING: --base-dir resolved to {candidate}, but it does not directly contain centrality folders.\n"
                f"         Current directory {cwd} does contain them, so I will use it as base-dir instead.",
                file=sys.stderr,
            )
            return cwd

    # Keep the explicit path so the downstream error message remains informative.
    return candidate


def resolve_outdir(outdir_arg: str, base_dir: Path) -> Path:
    """Resolve --outdir, with the same safety net as --base-dir.

    If the script is run from inside BASE and the user passes e.g.
    --outdir AuAu200-1.3/RCP_from_LIDO_spectra, avoid creating
    BASE/AuAu200-1.3/RCP_from_LIDO_spectra and instead use
    BASE/RCP_from_LIDO_spectra.
    """
    cwd = Path.cwd().resolve()
    raw = Path(outdir_arg).expanduser()

    if raw.is_absolute():
        return raw.resolve()

    parts = raw.parts
    if base_dir.resolve() == cwd and parts and parts[0] == cwd.name:
        fixed = (cwd / Path(*parts[1:])).resolve() if len(parts) > 1 else cwd
        print(
            f"WARNING: --outdir starts with the current base directory name ({cwd.name}).\n"
            f"         I will write outputs to {fixed} instead of {cwd / raw}.",
            file=sys.stderr,
        )
        return fixed

    return (cwd / raw).resolve()


def have_old_combined_layout(base_dir: Path) -> bool:
    return all((centrality_path(base_dir, cent) / OLD_COMBINED_INPUT_NAME).exists() for cent in CENTRALITIES)


def discover_files_for_centrality(
    base_dir: Path,
    cent: str,
    input_name: Optional[str],
    input_globs: Sequence[str],
) -> List[Path]:
    cent_dir = centrality_path(base_dir, cent)
    if not cent_dir.exists():
        raise FileNotFoundError(f"Missing centrality directory: {cent_dir}")

    if input_name is not None:
        path = cent_dir / input_name
        if not path.exists():
            raise FileNotFoundError(
                f"Missing input file for centrality {cent}: {path}\n"
                "Expected structure: BASE/0-10/file.dat, BASE/10-40/file.dat, BASE/40-80/file.dat"
            )
        return [path]

    # Backward compatibility: if the old combined file exists in all centralities,
    # use it automatically.
    if have_old_combined_layout(base_dir):
        return [cent_dir / OLD_COMBINED_INPUT_NAME]

    files: List[Path] = []
    seen = set()
    for pattern in input_globs:
        for path in sorted(cent_dir.glob(pattern)):
            if path in seen:
                continue
            seen.add(path)
            files.append(path)

    if not files:
        patterns = ", ".join(input_globs)
        raise FileNotFoundError(
            f"No input files found for centrality {cent} in {cent_dir}\n"
            f"Searched patterns: {patterns}\n"
            f"You can override this with --input-name or --input-glob."
        )

    return files


def read_spectra_by_observable(
    base_dir: Path,
    input_name: Optional[str],
    input_globs: Sequence[str],
) -> Dict[str, Dict[str, SpectrumEntry]]:
    """Return mapping observable -> centrality -> SpectrumEntry."""
    by_observable: Dict[str, Dict[str, SpectrumEntry]] = {}
    loaded_by_cent: Dict[str, List[SpectrumFile]] = {}

    for cent in CENTRALITIES:
        paths = discover_files_for_centrality(base_dir, cent, input_name, input_globs)
        loaded_by_cent[cent] = []
        for path in paths:
            spec = SpectrumFile(path)
            loaded_by_cent[cent].append(spec)
            for column_name in spec.value_columns:
                obs = canonical_observable_name(path, spec, column_name)
                if cent in by_observable.setdefault(obs, {}):
                    prev = by_observable[obs][cent].path
                    raise RuntimeError(
                        f"Observable {obs} appears more than once for centrality {cent}:\n"
                        f"  {prev}\n"
                        f"  {path}\n"
                        "Please narrow --input-glob or use --input-name."
                    )
                by_observable[obs][cent] = SpectrumEntry(spec, column_name, obs)

    complete: Dict[str, Dict[str, SpectrumEntry]] = {}
    incomplete: Dict[str, List[str]] = {}
    for obs, cent_map in by_observable.items():
        missing = [cent for cent in CENTRALITIES if cent not in cent_map]
        if missing:
            incomplete[obs] = missing
        else:
            complete[obs] = cent_map

    if not complete:
        details = ""
        if incomplete:
            details = "\nIncomplete observables:\n" + "\n".join(
                f"  {obs}: missing {', '.join(missing)}" for obs, missing in incomplete.items()
            )
        raise RuntimeError("No observable was found in all centrality bins." + details)

    if incomplete:
        print("WARNING: skipping observables not present in all centrality bins:", file=sys.stderr)
        for obs, missing in incomplete.items():
            print(f"  {obs}: missing {', '.join(missing)}", file=sys.stderr)

    print("Loaded input files:")
    for cent in CENTRALITIES:
        print(f"  {cent:>5s}:")
        for spec in loaded_by_cent[cent]:
            obs_list = ", ".join(spec.value_columns)
            print(f"         {spec.path}  [{obs_list}]")

    return complete


def ordered_observables(spectra_by_observable: Dict[str, Dict[str, SpectrumFile]]) -> List[str]:
    preferred = [
        "lambda_0d5_1",
        "lambda_1d0_1",
        "lambda_1d5_1",
        "lambda_2d0_1",
        "lambda_3d0_1",
        "sqrt_lambda_0_2",
        "pT",
        "z",
    ]
    ordered = [obs for obs in preferred if obs in spectra_by_observable]
    ordered += sorted(obs for obs in spectra_by_observable if obs not in set(ordered))
    return ordered


def align_pair(
    spec_num: SpectrumFile,
    spec_den: SpectrumFile,
    observable: str,
    rtol: float = 1e-10,
    atol: float = 1e-14,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return common x, numerator y/stat, denominator y/stat."""
    x_num = spec_num.x
    x_den = spec_den.x

    if len(x_num) == len(x_den) and np.allclose(x_num, x_den, rtol=rtol, atol=atol):
        return (
            x_num.copy(),
            spec_num.y(observable).copy(),
            spec_num.stat(observable).copy(),
            spec_den.y(observable).copy(),
            spec_den.stat(observable).copy(),
        )

    # Fallback for slightly different bin lists: use rounded common x values.
    def key(x: float) -> str:
        return f"{x:.12g}"

    idx_num = {key(float(x)): i for i, x in enumerate(x_num)}
    idx_den = {key(float(x)): i for i, x in enumerate(x_den)}
    common_keys = sorted(set(idx_num) & set(idx_den), key=lambda k: float(k))

    if not common_keys:
        raise RuntimeError(
            f"No common x values between {spec_num.path} and {spec_den.path} "
            f"for observable {observable}."
        )

    i_num = np.array([idx_num[k] for k in common_keys], dtype=int)
    i_den = np.array([idx_den[k] for k in common_keys], dtype=int)

    print(
        f"WARNING: x bins differ for {observable}; using {len(common_keys)} common points.",
        file=sys.stderr,
    )

    return (
        x_num[i_num].copy(),
        spec_num.y(observable)[i_num].copy(),
        spec_num.stat(observable)[i_num].copy(),
        spec_den.y(observable)[i_den].copy(),
        spec_den.stat(observable)[i_den].copy(),
    )


def compute_rcp(
    x: np.ndarray,
    y_num: np.ndarray,
    e_num: np.ndarray,
    y_den: np.ndarray,
    e_den: np.ndarray,
    ncoll_num: float,
    ncoll_den: float,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return raw ratio, Ncoll factor, RCP, RCP stat error."""
    factor = ncoll_den / ncoll_num

    raw_ratio = np.full_like(x, np.nan, dtype=float)
    rcp = np.full_like(x, np.nan, dtype=float)
    rcp_err = np.full_like(x, np.nan, dtype=float)

    valid = (
        np.isfinite(y_num)
        & np.isfinite(y_den)
        & np.isfinite(e_num)
        & np.isfinite(e_den)
        & (y_den != 0.0)
    )

    raw_ratio[valid] = y_num[valid] / y_den[valid]
    rcp[valid] = factor * raw_ratio[valid]

    # Absolute derivative-based propagation. This is safer than relative
    # propagation when y_num is zero.
    term_num = (factor / y_den[valid] * e_num[valid]) ** 2
    term_den = (factor * y_num[valid] / (y_den[valid] ** 2) * e_den[valid]) ** 2
    rcp_err[valid] = np.sqrt(term_num + term_den)

    return raw_ratio, np.full_like(x, factor, dtype=float), rcp, rcp_err


def write_tsv(path: Path, rows: Iterable[dict], fieldnames: List[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def finite_for_plot(x: np.ndarray, y: np.ndarray, ey: np.ndarray, logy: bool = False) -> np.ndarray:
    mask = np.isfinite(x) & np.isfinite(y) & np.isfinite(ey)
    mask &= x > 0.0
    if logy:
        mask &= y > 0.0
    return mask


def setup_axis(ax, args, xlabel: str, ylabel: str = r"$R_{CP}$") -> None:
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(True, alpha=0.28, linewidth=0.7)
    ax.tick_params(direction="in", top=True, right=True)
    if args.logx:
        ax.set_xscale("log")
    if args.logy:
        ax.set_yscale("log")


def decorate_axis(ax, args, title: str) -> None:
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=9)

    # Keep the plot data-focused. Draw y=1 only if it naturally falls into
    # the displayed data range, unless --force-unity-line is requested.
    ymin, ymax = ax.get_ylim()
    if args.force_unity_line or (ymin < 1.0 < ymax):
        ax.axhline(1.0, linestyle="--", linewidth=1.0, alpha=0.6)
        if not args.force_unity_line:
            ax.set_ylim(ymin, ymax)


def plot_one_observable(
    observable: str,
    results_by_ratio: Dict[str, dict],
    outdir: Path,
    args,
) -> None:
    label = pretty_observable(observable)

    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    for ratio_label, result in results_by_ratio.items():
        x = result["x"]
        y = result["rcp"]
        ey = result["rcp_stat"]
        mask = finite_for_plot(x, y, ey, logy=args.logy)
        if not np.any(mask):
            continue
        ax.errorbar(
            x[mask],
            y[mask],
            yerr=ey[mask],
            marker="o",
            markersize=3.8,
            linewidth=1.2,
            elinewidth=0.9,
            capsize=2.0,
            label=ratio_label,
        )

    setup_axis(ax, args, xlabel=label)
    decorate_axis(ax, args, f"LIDO, {label}, Ncoll-scaled")

    text = (
        r"anti-$k_T$, $R=0.4$, $|\eta_{Jet}|<0.6$" + "\n" +
        r"$5<p_{T,Jet}<20$ GeV/$c$, $1<p_{T,D^0}<10$ GeV/$c$"
    )
    ax.text(0.03, 0.03, text, transform=ax.transAxes, fontsize=9, va="bottom")

    fig.tight_layout()
    fig.savefig(outdir / f"RCP_{safe_observable(observable)}.pdf")
    fig.savefig(outdir / f"RCP_{safe_observable(observable)}.png", dpi=180)
    plt.close(fig)


def plot_summary_pdf(
    observables: List[str],
    all_results: Dict[str, Dict[str, dict]],
    outdir: Path,
    args,
) -> None:
    pdf_path = outdir / "RCP_summary_all_observables.pdf"
    with PdfPages(pdf_path) as pdf:
        # One page per observable, useful for detailed inspection.
        for obs in observables:
            label = pretty_observable(obs)
            fig, ax = plt.subplots(figsize=(7.2, 5.2))
            for ratio_label, result in all_results[obs].items():
                x = result["x"]
                y = result["rcp"]
                ey = result["rcp_stat"]
                mask = finite_for_plot(x, y, ey, logy=args.logy)
                if not np.any(mask):
                    continue
                ax.errorbar(
                    x[mask],
                    y[mask],
                    yerr=ey[mask],
                    marker="o",
                    markersize=3.8,
                    linewidth=1.2,
                    elinewidth=0.9,
                    capsize=2.0,
                    label=ratio_label,
                )
            setup_axis(ax, args, xlabel=label)
            decorate_axis(ax, args, f"LIDO, {label}, Ncoll-scaled")
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

        # Compact overview page.
        nobs = len(observables)
        ncols = 3
        nrows = int(math.ceil(nobs / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(14.0, 4.2 * nrows), squeeze=False)
        for i, obs in enumerate(observables):
            ax = axes[i // ncols][i % ncols]
            label = pretty_observable(obs)
            for ratio_label, result in all_results[obs].items():
                x = result["x"]
                y = result["rcp"]
                ey = result["rcp_stat"]
                mask = finite_for_plot(x, y, ey, logy=args.logy)
                if not np.any(mask):
                    continue
                ax.errorbar(
                    x[mask],
                    y[mask],
                    yerr=ey[mask],
                    marker="o",
                    markersize=2.8,
                    linewidth=1.0,
                    elinewidth=0.7,
                    capsize=1.5,
                    label=ratio_label,
                )
            setup_axis(ax, args, xlabel=label)
            ax.set_title(label)
            if i == 0:
                ax.legend(frameon=False, fontsize=8)

        for j in range(nobs, nrows * ncols):
            axes[j // ncols][j % ncols].axis("off")

        fig.suptitle("LIDO R_CP from per-event spectra, Ncoll-scaled", y=0.995)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)


def infer_edges_from_centers(x: np.ndarray) -> np.ndarray:
    """Estimate TH1 bin edges from bin centers when explicit edges are unknown."""
    x = np.asarray(x, dtype=float)
    if len(x) == 0:
        raise RuntimeError("Cannot infer bin edges from an empty x array.")
    if len(x) == 1:
        width = 1.0
        return np.array([x[0] - 0.5 * width, x[0] + 0.5 * width], dtype=float)

    edges = np.empty(len(x) + 1, dtype=float)
    edges[1:-1] = 0.5 * (x[:-1] + x[1:])
    edges[0] = x[0] - 0.5 * (x[1] - x[0])
    edges[-1] = x[-1] + 0.5 * (x[-1] - x[-2])
    return edges


def edges_for_observable(observable: str, x: np.ndarray) -> np.ndarray:
    """Return TH1D bin edges for a given observable."""
    if observable in BIN_EDGES:
        edges = np.asarray(BIN_EDGES[observable], dtype=float)
        if len(edges) == len(x) + 1:
            centers = 0.5 * (edges[:-1] + edges[1:])
            if np.allclose(centers, x, rtol=1e-6, atol=1e-12):
                return edges
            print(
                f"WARNING: predefined bin edges for {observable} do not match the x centers in the file. "
                "Using inferred edges instead.",
                file=sys.stderr,
            )
        else:
            print(
                f"WARNING: predefined bin edges for {observable} have {len(edges) - 1} bins, "
                f"but the data have {len(x)} points. Using inferred edges instead.",
                file=sys.stderr,
            )
    return infer_edges_from_centers(x)


def cpp_string(text: str) -> str:
    """Return a C++ string literal."""
    return '"' + text.replace('\\', '\\\\').replace('"', '\\"').replace('\n', '\\n') + '"'


def cpp_array(values: np.ndarray) -> str:
    """Format a C++ double array initializer."""
    out = []
    for v in values:
        fv = float(v)
        if not math.isfinite(fv):
            fv = 0.0
        out.append(f"{fv:.17g}")
    return "{" + ", ".join(out) + "}"


def write_root_macro_fallback(
    root_path: Path,
    macro_path: Path,
    observables: List[str],
    all_results: Dict[str, Dict[str, dict]],
    spectra_by_observable: Optional[Dict[str, Dict[str, SpectrumEntry]]] = None,
    root_executable: str = "root",
) -> bool:
    """Create lido_model_rcp.root via a temporary ROOT C++ macro.

    This path does not need PyROOT. It only needs the command-line ROOT executable,
    so it works in environments where `root` works but `python3 -c "import ROOT"`
    does not, which is common when a Conda Python is active.
    """
    root_cmd = shutil.which(root_executable)
    if root_cmd is None:
        print(
            f"WARNING: PyROOT is not available and ROOT executable '{root_executable}' was not found in PATH.\n"
            f"         lido_model_rcp.root was not created. Try running `which root` and source the correct thisroot.sh.",
            file=sys.stderr,
        )
        return False

    macro_path.parent.mkdir(parents=True, exist_ok=True)
    root_path.parent.mkdir(parents=True, exist_ok=True)

    lines: List[str] = []
    lines.append('#include "TFile.h"')
    lines.append('#include "TDirectory.h"')
    lines.append('#include "TH1D.h"')
    lines.append('#include "TGraphErrors.h"')
    lines.append('#include "TString.h"')
    lines.append('')
    lines.append('void WriteOne(TDirectory* dir, const char* baseName, const char* title,')
    lines.append('              int nBins, const double* edges, const double* yHist, const double* eyHist,')
    lines.append('              int nGraph, const double* xGraph, const double* yGraph, const double* exGraph, const double* eyGraph)')
    lines.append('{')
    lines.append('  dir->cd();')
    lines.append('  TH1D* h = new TH1D(TString("h") + baseName, title, nBins, edges);')
    lines.append('  h->Sumw2();')
    lines.append('  for (int i = 0; i < nBins; ++i) {')
    lines.append('    h->SetBinContent(i + 1, yHist[i]);')
    lines.append('    h->SetBinError(i + 1, eyHist[i]);')
    lines.append('  }')
    lines.append('  h->Write();')
    lines.append('  TGraphErrors* g = new TGraphErrors(nGraph, xGraph, yGraph, exGraph, eyGraph);')
    lines.append('  g->SetName(TString("g") + baseName);')
    lines.append('  g->SetTitle(title);')
    lines.append('  g->Write();')
    lines.append('}')
    lines.append('')
    lines.append('void create_lido_model_rcp()')
    lines.append('{')
    lines.append(f'  TFile* fout = new TFile({cpp_string(str(root_path))}, "RECREATE");')
    lines.append('  if (!fout || fout->IsZombie()) { return; }')

    counter = 0
    for cent_num, cent_den in RATIO_PAIRS:
        ratio_label = f"{cent_num}/{cent_den}"
        ratio_name = root_ratio(cent_num, cent_den)
        dir_name = f"RCP_{ratio_name}"
        lines.append(f'  TDirectory* d_{ratio_name} = fout->mkdir({cpp_string(dir_name)});')
        lines.append(f'  d_{ratio_name}->cd();')

        for obs in observables:
            result = all_results.get(obs, {}).get(ratio_label)
            if result is None:
                continue

            x = np.asarray(result["x"], dtype=float)
            y = np.asarray(result["rcp"], dtype=float)
            ey = np.asarray(result["rcp_stat"], dtype=float)
            if len(x) == 0:
                continue

            edges = edges_for_observable(obs, x)
            if len(edges) != len(x) + 1:
                print(
                    f"WARNING: could not create ROOT histogram for {ratio_label} {obs}: "
                    f"edges length {len(edges)} is not n+1 for n={len(x)}.",
                    file=sys.stderr,
                )
                continue

            # Histogram keeps the full binning. Non-finite bins are written as zero.
            y_hist = np.array([float(v) if math.isfinite(float(v)) else 0.0 for v in y], dtype=float)
            ey_hist = np.array([float(v) if math.isfinite(float(v)) else 0.0 for v in ey], dtype=float)

            # Graph keeps only finite points.
            valid = np.isfinite(x) & np.isfinite(y) & np.isfinite(ey)
            if not np.any(valid):
                continue
            ex_all = 0.5 * (edges[1:] - edges[:-1])

            xv = x[valid].astype(float)
            yv = y[valid].astype(float)
            exv = ex_all[valid].astype(float)
            eyv = ey[valid].astype(float)

            obs_name = root_observable(obs)
            base_name = f"RCP_{ratio_name}_{obs_name}"
            title = f"LIDO {ratio_label} {obs_name};{obs_name};R_CP"

            prefix = f"a_{counter}"
            counter += 1
            lines.append(f'  // {ratio_label} {obs}')
            lines.append(f'  double {prefix}_edges[{len(edges)}] = {cpp_array(edges)};')
            lines.append(f'  double {prefix}_yh[{len(y_hist)}] = {cpp_array(y_hist)};')
            lines.append(f'  double {prefix}_eyh[{len(ey_hist)}] = {cpp_array(ey_hist)};')
            lines.append(f'  double {prefix}_xg[{len(xv)}] = {cpp_array(xv)};')
            lines.append(f'  double {prefix}_yg[{len(yv)}] = {cpp_array(yv)};')
            lines.append(f'  double {prefix}_exg[{len(exv)}] = {cpp_array(exv)};')
            lines.append(f'  double {prefix}_eyg[{len(eyv)}] = {cpp_array(eyv)};')
            lines.append(
                f'  WriteOne(d_{ratio_name}, {cpp_string(base_name)}, {cpp_string(title)}, '
                f'{len(x)}, {prefix}_edges, {prefix}_yh, {prefix}_eyh, '
                f'{len(xv)}, {prefix}_xg, {prefix}_yg, {prefix}_exg, {prefix}_eyg);'
            )

        lines.append('  fout->cd();')


    if spectra_by_observable is not None:
        for cent in CENTRALITIES:
            cent_name = root_centrality(cent)
            dir_name = f"Spectra_{cent_name}"
            lines.append(f'  TDirectory* d_spectra_{cent_name} = fout->mkdir({cpp_string(dir_name)});')
            lines.append(f'  d_spectra_{cent_name}->cd();')

            for obs in observables:
                entry = spectra_by_observable.get(obs, {}).get(cent)
                if entry is None:
                    continue

                x = np.asarray(entry.x, dtype=float)
                y = np.asarray(entry.y(), dtype=float)
                ey = np.asarray(entry.stat(), dtype=float)
                if len(x) == 0:
                    continue

                edges = edges_for_observable(obs, x)
                if len(edges) != len(x) + 1:
                    print(
                        f"WARNING: could not create ROOT spectrum histogram for {cent} {obs}: "
                        f"edges length {len(edges)} is not n+1 for n={len(x)}.",
                        file=sys.stderr,
                    )
                    continue

                y_hist = np.array([float(v) if math.isfinite(float(v)) else 0.0 for v in y], dtype=float)
                ey_hist = np.array([float(v) if math.isfinite(float(v)) else 0.0 for v in ey], dtype=float)

                valid = np.isfinite(x) & np.isfinite(y) & np.isfinite(ey)
                if not np.any(valid):
                    continue
                ex_all = 0.5 * (edges[1:] - edges[:-1])

                xv = x[valid].astype(float)
                yv = y[valid].astype(float)
                exv = ex_all[valid].astype(float)
                eyv = ey[valid].astype(float)

                obs_name = root_observable(obs)
                base_name = f"Spectra_{cent_name}_{obs_name}"
                title = f"LIDO {cent} {obs_name};{obs_name};per-event spectrum"

                prefix = f"a_{counter}"
                counter += 1
                lines.append(f'  // spectrum {cent} {obs}')
                lines.append(f'  double {prefix}_edges[{len(edges)}] = {cpp_array(edges)};')
                lines.append(f'  double {prefix}_yh[{len(y_hist)}] = {cpp_array(y_hist)};')
                lines.append(f'  double {prefix}_eyh[{len(ey_hist)}] = {cpp_array(ey_hist)};')
                lines.append(f'  double {prefix}_xg[{len(xv)}] = {cpp_array(xv)};')
                lines.append(f'  double {prefix}_yg[{len(yv)}] = {cpp_array(yv)};')
                lines.append(f'  double {prefix}_exg[{len(exv)}] = {cpp_array(exv)};')
                lines.append(f'  double {prefix}_eyg[{len(eyv)}] = {cpp_array(eyv)};')
                lines.append(
                    f'  WriteOne(d_spectra_{cent_name}, {cpp_string(base_name)}, {cpp_string(title)}, '
                    f'{len(x)}, {prefix}_edges, {prefix}_yh, {prefix}_eyh, '
                    f'{len(xv)}, {prefix}_xg, {prefix}_yg, {prefix}_exg, {prefix}_eyg);'
                )

            lines.append('  fout->cd();')

    lines.append('  fout->Write();')
    lines.append('  fout->Close();')
    lines.append('}')
    lines.append('')

    macro_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    cmd = [root_cmd, "-l", "-b", "-q", str(macro_path)]
    print("PyROOT is not available; trying ROOT C++ macro fallback:")
    print("  " + " ".join(cmd))
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.stdout:
        print(proc.stdout)

    if proc.returncode != 0:
        print(
            f"WARNING: ROOT macro fallback failed with exit code {proc.returncode}.\n"
            f"         Macro was kept here: {macro_path}",
            file=sys.stderr,
        )
        return False

    if not root_path.exists():
        print(
            f"WARNING: ROOT macro finished, but expected file was not found: {root_path}\n"
            f"         Macro was kept here: {macro_path}",
            file=sys.stderr,
        )
        return False

    print("ROOT file:", root_path)
    print("ROOT macro used:", macro_path)
    return True


def write_root_file(
    root_path: Path,
    observables: List[str],
    all_results: Dict[str, Dict[str, dict]],
    spectra_by_observable: Optional[Dict[str, Dict[str, SpectrumEntry]]] = None,
    root_executable: str = "root",
) -> bool:
    """Write R_CP and input spectra histograms/TGraphErrors to a ROOT file.

    Layout follows the older R_CP convention and adds spectra directories:

        RCP_0_10_over_10_40/gRCP_0_10_over_10_40_lambda_0d5
        RCP_0_10_over_10_40/hRCP_0_10_over_10_40_lambda_0d5
        Spectra_0_10/gSpectra_0_10_lambda_0d5
        Spectra_0_10/hSpectra_0_10_lambda_0d5
        ...

    First tries PyROOT. If PyROOT is not available, it writes and runs a ROOT C++
    macro, which only needs the command-line `root` executable.
    """
    try:
        import ROOT  # type: ignore
    except ImportError:
        macro_path = root_path.parent / "create_lido_model_rcp.C"
        return write_root_macro_fallback(
            root_path=root_path,
            macro_path=macro_path,
            observables=observables,
            all_results=all_results,
            spectra_by_observable=spectra_by_observable,
            root_executable=root_executable,
        )

    from array import array as c_array

    root_path.parent.mkdir(parents=True, exist_ok=True)
    fout = ROOT.TFile(str(root_path), "RECREATE")
    if not fout or fout.IsZombie():
        raise RuntimeError(f"Could not create ROOT file: {root_path}")

    for cent_num, cent_den in RATIO_PAIRS:
        ratio_label = f"{cent_num}/{cent_den}"
        ratio_name = root_ratio(cent_num, cent_den)
        dir_name = f"RCP_{ratio_name}"
        directory = fout.mkdir(dir_name)
        if not directory:
            raise RuntimeError(f"Could not create ROOT directory: {dir_name}")
        directory.cd()

        for obs in observables:
            result = all_results.get(obs, {}).get(ratio_label)
            if result is None:
                continue

            x = np.asarray(result["x"], dtype=float)
            y = np.asarray(result["rcp"], dtype=float)
            ey = np.asarray(result["rcp_stat"], dtype=float)
            valid = np.isfinite(x) & np.isfinite(y) & np.isfinite(ey)
            if not np.any(valid):
                continue

            # Keep the histogram binning consistent with the input x values.
            # Invalid y values are written as empty bins with zero error.
            edges = edges_for_observable(obs, x)
            obs_name = root_observable(obs)
            base_name = f"RCP_{ratio_name}_{obs_name}"
            title = f"LIDO {ratio_label} {obs_name};{obs_name};R_CP"

            edge_array = c_array("d", [float(e) for e in edges])
            h = ROOT.TH1D(f"h{base_name}", title, len(x), edge_array)
            h.Sumw2()
            for i in range(len(x)):
                if np.isfinite(y[i]):
                    h.SetBinContent(i + 1, float(y[i]))
                else:
                    h.SetBinContent(i + 1, 0.0)
                if np.isfinite(ey[i]):
                    h.SetBinError(i + 1, float(ey[i]))
                else:
                    h.SetBinError(i + 1, 0.0)
            h.Write()

            xv = x[valid].astype("float64")
            yv = y[valid].astype("float64")
            eyv = ey[valid].astype("float64")
            # Use half-bin widths as x errors when the histogram binning is known.
            ex_all = 0.5 * (edges[1:] - edges[:-1])
            exv = ex_all[valid].astype("float64")
            xv_arr = c_array("d", [float(v) for v in xv])
            yv_arr = c_array("d", [float(v) for v in yv])
            exv_arr = c_array("d", [float(v) for v in exv])
            eyv_arr = c_array("d", [float(v) for v in eyv])
            g = ROOT.TGraphErrors(len(xv_arr), xv_arr, yv_arr, exv_arr, eyv_arr)
            g.SetName(f"g{base_name}")
            g.SetTitle(title)
            g.Write()

        fout.cd()


    if spectra_by_observable is not None:
        for cent in CENTRALITIES:
            cent_name = root_centrality(cent)
            dir_name = f"Spectra_{cent_name}"
            directory = fout.mkdir(dir_name)
            if not directory:
                raise RuntimeError(f"Could not create ROOT directory: {dir_name}")
            directory.cd()

            for obs in observables:
                entry = spectra_by_observable.get(obs, {}).get(cent)
                if entry is None:
                    continue

                x = np.asarray(entry.x, dtype=float)
                y = np.asarray(entry.y(), dtype=float)
                ey = np.asarray(entry.stat(), dtype=float)
                valid = np.isfinite(x) & np.isfinite(y) & np.isfinite(ey)
                if not np.any(valid):
                    continue

                edges = edges_for_observable(obs, x)
                obs_name = root_observable(obs)
                base_name = f"Spectra_{cent_name}_{obs_name}"
                title = f"LIDO {cent} {obs_name};{obs_name};per-event spectrum"

                edge_array = c_array("d", [float(e) for e in edges])
                h = ROOT.TH1D(f"h{base_name}", title, len(x), edge_array)
                h.Sumw2()
                for i in range(len(x)):
                    h.SetBinContent(i + 1, float(y[i]) if np.isfinite(y[i]) else 0.0)
                    h.SetBinError(i + 1, float(ey[i]) if np.isfinite(ey[i]) else 0.0)
                h.Write()

                xv = x[valid].astype("float64")
                yv = y[valid].astype("float64")
                eyv = ey[valid].astype("float64")
                ex_all = 0.5 * (edges[1:] - edges[:-1])
                exv = ex_all[valid].astype("float64")
                xv_arr = c_array("d", [float(v) for v in xv])
                yv_arr = c_array("d", [float(v) for v in yv])
                exv_arr = c_array("d", [float(v) for v in exv])
                eyv_arr = c_array("d", [float(v) for v in eyv])
                g = ROOT.TGraphErrors(len(xv_arr), xv_arr, yv_arr, exv_arr, eyv_arr)
                g.SetName(f"g{base_name}")
                g.SetTitle(title)
                g.Write()

            fout.cd()

    fout.Close()
    print("ROOT file:", root_path)
    return True

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute Ncoll-scaled R_CP from LIDO per-event angularity spectra."
    )
    parser.add_argument(
        "--base-dir",
        default=".",
        help="Directory containing 0-10/, 10-40/, 40-80/ subdirectories. Default: current directory.",
    )
    parser.add_argument(
        "--input-name",
        default=None,
        help=(
            "Input file name inside each centrality directory. Use this for the old single-file layout. "
            "If omitted, the script first tries merged_R_0.4_jet-angularities.dat and otherwise auto-scans angularity files."
        ),
    )
    parser.add_argument(
        "--input-glob",
        nargs="+",
        default=list(DEFAULT_INPUT_GLOBS),
        help=(
            "Glob pattern(s) inside each centrality directory for the new multi-file layout. "
            "Default: merged_R_0.4_lambda-*.dat merged_R_0.4_sqrt-lambda-*.dat merged_R_0.4_jet-spectra.dat merged_R_0.4_jet-z.dat"
        ),
    )
    parser.add_argument(
        "--outdir",
        default="RCP_from_LIDO_spectra",
        help="Output directory for plots, TSV tables, and the ROOT file.",
    )
    parser.add_argument(
        "--root-file",
        default="lido_model_rcp.root",
        help="ROOT output file name. Relative paths are written inside --outdir. Default: lido_model_rcp.root",
    )
    parser.add_argument(
        "--no-root-file",
        action="store_true",
        help="Do not create the ROOT output file.",
    )
    parser.add_argument(
        "--root-exec",
        default="root",
        help="ROOT executable used for the C++ macro fallback when PyROOT is unavailable. Default: root",
    )
    parser.add_argument(
        "--logx",
        action="store_true",
        help="Use log x-axis. Default is linear x-axis.",
    )
    parser.add_argument(
        "--logy",
        action="store_true",
        help="Use logarithmic y-axis. Useful if R_CP spans many orders of magnitude.",
    )
    parser.add_argument(
        "--force-unity-line",
        action="store_true",
        help="Force y=1 reference line into the plot range. By default plots stay data-focused.",
    )
    args = parser.parse_args()

    base_dir = resolve_base_dir(args.base_dir)
    outdir = resolve_outdir(args.outdir, base_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    spectra_by_observable = read_spectra_by_observable(
        base_dir=base_dir,
        input_name=args.input_name,
        input_globs=args.input_glob,
    )
    observables = ordered_observables(spectra_by_observable)

    print("\nUsing Ncoll:")
    for cent in CENTRALITIES:
        print(f"  {cent:>5s}: {NCOLL[cent]:g}")
    print("\nCommon observables:")
    for obs in observables:
        print(f"  {obs}")

    fieldnames = [
        "ratio",
        "observable",
        "x_lambda",
        "yield_num",
        "stat_num",
        "yield_den",
        "stat_den",
        "raw_per_event_ratio",
        "ncoll_factor",
        "RCP",
        "RCP_stat",
        "Ncoll_num",
        "Ncoll_den",
        "source_num",
        "source_den",
    ]

    all_rows: List[dict] = []
    all_results: Dict[str, Dict[str, dict]] = {obs: {} for obs in observables}

    for obs in observables:
        cent_map = spectra_by_observable[obs]
        for cent_num, cent_den in RATIO_PAIRS:
            ratio_label = f"{cent_num}/{cent_den}"
            spec_num = cent_map[cent_num]
            spec_den = cent_map[cent_den]
            x, y_num, e_num, y_den, e_den = align_pair(spec_num, spec_den, obs)

            raw_ratio, factor_arr, rcp, rcp_err = compute_rcp(
                x,
                y_num,
                e_num,
                y_den,
                e_den,
                NCOLL[cent_num],
                NCOLL[cent_den],
            )

            result = {
                "x": x,
                "y_num": y_num,
                "e_num": e_num,
                "y_den": y_den,
                "e_den": e_den,
                "raw_ratio": raw_ratio,
                "factor": factor_arr,
                "rcp": rcp,
                "rcp_stat": rcp_err,
            }
            all_results[obs][ratio_label] = result

            rows_this = []
            for i in range(len(x)):
                row = {
                    "ratio": ratio_label,
                    "observable": obs,
                    "x_lambda": f"{x[i]:.10e}",
                    "yield_num": f"{y_num[i]:.10e}",
                    "stat_num": f"{e_num[i]:.10e}",
                    "yield_den": f"{y_den[i]:.10e}",
                    "stat_den": f"{e_den[i]:.10e}",
                    "raw_per_event_ratio": f"{raw_ratio[i]:.10e}" if np.isfinite(raw_ratio[i]) else "nan",
                    "ncoll_factor": f"{factor_arr[i]:.10e}",
                    "RCP": f"{rcp[i]:.10e}" if np.isfinite(rcp[i]) else "nan",
                    "RCP_stat": f"{rcp_err[i]:.10e}" if np.isfinite(rcp_err[i]) else "nan",
                    "Ncoll_num": f"{NCOLL[cent_num]:.10e}",
                    "Ncoll_den": f"{NCOLL[cent_den]:.10e}",
                    "source_num": str(spec_num.path),
                    "source_den": str(spec_den.path),
                }
                rows_this.append(row)
                all_rows.append(row)

            individual_name = f"RCP_{clean_filename(ratio_label)}_{safe_observable(obs)}.tsv"
            write_tsv(outdir / individual_name, rows_this, fieldnames)

    write_tsv(outdir / "RCP_all_observables.tsv", all_rows, fieldnames)

    for obs in observables:
        plot_one_observable(obs, all_results[obs], outdir, args)
    plot_summary_pdf(observables, all_results, outdir, args)

    root_path = Path(args.root_file).expanduser()
    if not root_path.is_absolute():
        root_path = outdir / root_path
    root_written = False
    if not args.no_root_file:
        root_written = write_root_file(
            root_path.resolve(),
            observables,
            all_results,
            spectra_by_observable=spectra_by_observable,
            root_executable=args.root_exec,
        )

    print(f"\nDone. Outputs written to: {outdir}")
    print("Main table:", outdir / "RCP_all_observables.tsv")
    print("Summary PDF:", outdir / "RCP_summary_all_observables.pdf")
    if root_written:
        print("ROOT file:", root_path.resolve())


if __name__ == "__main__":
    main()
