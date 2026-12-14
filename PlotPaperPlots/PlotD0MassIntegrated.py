#!/usr/bin/env python3
"""Representative centrality-integrated D0 invariant-mass fit.

The script reads the ``jets`` tree from ``Output_ICS2.root`` and reproduces
the nominal RooFit mass model used in ``Simple_splot.C``:

  * unweighted extended unbinned fit;
  * one Gaussian for the signal;
  * one exponential for the combinatorial background;
  * fit range 1.75 < m(Kpi) < 2.02 GeV/c^2;
  * 50 bins in the displayed mass spectrum.

Uses uproot, NumPy, SciPy, iminuit and Matplotlib without PyROOT.

The displayed figure of merit is S/sqrt(S+B).  S and B are obtained from the
fitted component yields multiplied by their normalized PDF integrals within
mu +/- 5 sigma.  This is preferable to applying sWeights to the discriminating
mass variable itself.

Run from the project root:
    python3 PlotPaperPlots/PlotD0MassIntegrated.py --run FinalRuns/RUN_ID
Alternatively pass a nominal Output_ICS2.root file as positional input.
The default selection keeps the jet acceptance without any additional jet pT cut.
This is one illustrative fit over the merged candidates, not a sum of fits.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
import sys

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import uproot
    from scipy.special import ndtr
    from iminuit import Minuit
except ImportError as exc:
    raise SystemExit(
        f"Missing dependency: {exc}. Run bash PlotPaperPlots/run_plot.sh --setup"
    ) from exc

MASS_MIN = 1.75
MASS_MAX = 2.02
N_MASS_BINS = 50
CENTRALITY_MIN = 0.0
CENTRALITY_MAX = 80.0
JET_RADIUS = 0.4
SIGNIFICANCE_NSIGMA = 5.0


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Fit the 0-80% D0 invariant-mass distribution with a Gaussian "
            "signal and exponential background."
        )
    )
    from paper_config import read_config
    cfg = read_config()
    parser.add_argument("--config", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("input", nargs="?", type=Path, help="nominal Output_ICS2.root")
    group.add_argument("--run", type=Path, help="one FinalRuns directory (1-10)")
    parser.add_argument("-o", "--output", type=Path, help="output PDF path")
    parser.add_argument("--min-d0-pt", type=float, default=1.0)
    parser.add_argument("--max-d0-pt", type=float, default=10.0)
    parser.add_argument("--min-jet-pt", type=float)
    parser.add_argument("--max-jet-pt", type=float)
    parser.add_argument("--max-abs-jet-eta", type=float, default=0.6)
    parser.add_argument("--max-abs-d0-rapidity", type=float, default=0.6)
    parser.add_argument("--hatch", action="store_true", help="Hatch the two fitted components")
    parser.add_argument("--no-hatch", dest="hatch", action="store_false")
    allowed = {"min_d0_pt", "max_d0_pt", "min_jet_pt", "max_jet_pt",
               "max_abs_jet_eta", "max_abs_d0_rapidity", "hatch"}
    if set(cfg["mass"]) - allowed:
        parser.error("Unknown mass selection key in JSON")
    parser.set_defaults(**cfg["mass"])
    args = parser.parse_args()
    if not args.input and not args.run:
        args.run = cfg.get("run")
        if not args.run:
            parser.error("Supply input, --run or run in paper_plots.json")
    if args.run:
        args.input = args.run / "Output" / "Output_ICS2.root"
    if (args.min_jet_pt is None) != (args.max_jet_pt is None):
        parser.error("Provide both jet pT limits or neither.")
    if args.min_jet_pt is not None and not args.min_jet_pt < args.max_jet_pt:
        parser.error("Invalid jet pT interval")
    if not (1 <= args.min_d0_pt < args.max_d0_pt <= 10 and
            0 < args.max_abs_jet_eta <= .6 and 0 < args.max_abs_d0_rapidity <= .6):
        parser.error("Selection outside nominal sPlot acceptance")
    if not args.output:
        folder = args.run / "PaperPlots" if args.run else Path(".")
        tag = f"D0MassFit_0_80_D0Pt_{args.min_d0_pt:g}_{args.max_d0_pt:g}"
        if args.min_jet_pt is not None:
            tag += f"_JetPt_{args.min_jet_pt:g}_{args.max_jet_pt:g}"
        if args.hatch:
            tag += "_hatched"
        args.output = folder / (tag + ".pdf")
    if args.output.suffix.lower() != ".pdf":
        parser.error("Output must be a PDF")
    return args


def configure_backends() -> None:
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams.update(
        {
            "font.size": 17,
            "axes.labelsize": 21,
            "axes.linewidth": 1.2,
            "xtick.labelsize": 16,
            "ytick.labelsize": 16,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "xtick.major.size": 6,
            "ytick.major.size": 6,
            "xtick.minor.size": 3,
            "ytick.minor.size": 3,
            "legend.fontsize": 15.5,
            "mathtext.fontset": "stix",
            "figure.dpi": 120,
            "savefig.bbox": "tight",
        }
    )


def read_masses(args):
    # Compare in double precision, including values read from float branches.
    cuts = {
        "d0Mass": (MASS_MIN, MASS_MAX),
        "centralityAlt": (CENTRALITY_MIN, CENTRALITY_MAX),
        "d0Pt": (args.min_d0_pt, args.max_d0_pt),
        "jetEta": (-args.max_abs_jet_eta, args.max_abs_jet_eta),
        "d0Rapidity": (-args.max_abs_d0_rapidity, args.max_abs_d0_rapidity),
    }
    if args.min_jet_pt is not None:
        cuts["jetPt"] = (args.min_jet_pt, args.max_jet_pt)
    parts = []
    with uproot.open(str(args.input.expanduser())) as source:
        tree = source["jets"]
        missing = set(cuts).difference(tree.keys())
        if missing:
            raise KeyError("Missing branches: " + ", ".join(sorted(missing)))
        entries = tree.num_entries
        for batch in tree.iterate(list(cuts), library="np", step_size=250000):
            keep = np.ones(len(batch["d0Mass"]), dtype=bool)
            for name, (low, high) in cuts.items():
                x = np.asarray(batch[name], dtype=float)
                if x.ndim != 1:
                    raise ValueError(f"Expected scalar branch {name}")
                keep &= x >= low
                keep &= (x < high if name in ("d0Mass", "centralityAlt") else x <= high)
            parts.append(np.asarray(batch["d0Mass"][keep], dtype=float))
    return entries, np.concatenate(parts) if parts else np.empty(0)


def gaussian_integral(a, b, mean, sigma):
    return ndtr((b-mean)/sigma) - ndtr((a-mean)/sigma)


def exp_integral(a, b, slope):
    # Shift the origin to the lower mass edge. The constant cancels.
    if slope == 0:
        return b-a
    return math.exp(slope*(a-MASS_MIN)) * math.expm1(slope*(b-a)) / slope


def components(x, mean, sigma, slope, ns, nb):
    gs = gaussian_integral(MASS_MIN, MASS_MAX, mean, sigma)
    gb = exp_integral(MASS_MIN, MASS_MAX, slope)
    signal = ns * np.exp(-0.5*((x-mean)/sigma)**2) / (sigma*math.sqrt(2*math.pi)*gs)
    background = nb * np.exp(slope*(x-MASS_MIN)) / gb
    return signal, background


def fit_masses(masses):
    n = len(masses)
    if n < 10:
        raise ValueError(f"Only {n} candidates passed the selection.")

    def nll(mean, sigma, slope, ns, nb):
        # Extended negative log likelihood up to a parameter-independent constant.
        value = ns + nb
        for i in range(0, n, 250000):
            s, b = components(masses[i:i+250000], mean, sigma, slope, ns, nb)
            density = s+b
            if np.any(density <= 0):
                return np.inf
            value -= np.log(density).sum()
        return value

    fit = Minuit(nll, mean=1.864, sigma=.010, slope=-2., ns=.10*n, nb=.90*n)
    fit.errordef = Minuit.LIKELIHOOD
    fit.limits["mean"] = (MASS_MIN, MASS_MAX)
    fit.limits["sigma"] = (.001, .100)
    fit.limits["slope"] = (-10., 0.)
    fit.limits["ns"] = fit.limits["nb"] = (0., max(1.e6, 2.*n))
    fit.migrad()
    fit.hesse()
    if not fit.valid or not fit.fmin.has_accurate_covar:
        raise RuntimeError(f"Fit or covariance failed quality checks.\n{fit}")
    if fit.fmin.has_parameters_at_limit:
        print(f"WARNING: parameter near limit.\n{fit.params}", file=sys.stderr)
    return fit


def format_mev(value, error):
    """Inputs in GeV. Keep two significant figures for errors starting with 1."""
    from decimal import Decimal, ROUND_HALF_UP
    central = Decimal(str(value)) * 1000
    unc = Decimal(str(error)) * 1000
    if not unc.is_finite() or unc <= 0:
        raise ValueError("Invalid fit uncertainty")
    digits = 2 if unc.as_tuple().digits[0] == 1 else 1
    step = Decimal(1).scaleb(unc.adjusted() - digits + 1)
    v = central.quantize(step, rounding=ROUND_HALF_UP)
    e = unc.quantize(step, rounding=ROUND_HALF_UP)
    return rf"({v:f}\pm {e:f})"


def run_fit(args):
    configure_backends()
    output_path = args.output.expanduser()
    print("Input:", args.input.expanduser().resolve(), flush=True)
    n_input_entries, masses = read_masses(args)
    n_selected = len(masses)
    print(f"Selected {n_selected} of {n_input_entries} candidates", flush=True)
    fit = fit_masses(masses)
    mean_value, sigma_value, slope, n_signal, n_background = fit.values
    mean_error, sigma_error = fit.errors["mean"], fit.errors["sigma"]
    lo = max(MASS_MIN, mean_value - SIGNIFICANCE_NSIGMA*sigma_value)
    hi = min(MASS_MAX, mean_value + SIGNIFICANCE_NSIGMA*sigma_value)
    signal_in_window = (n_signal * gaussian_integral(lo, hi, mean_value, sigma_value)
                        / gaussian_integral(MASS_MIN, MASS_MAX, mean_value, sigma_value))
    background_in_window = (n_background * exp_integral(lo, hi, slope)
                            / exp_integral(MASS_MIN, MASS_MAX, slope))
    significance = signal_in_window / math.sqrt(signal_in_window + background_in_window)

    # Binning is only used for display.
    counts, edges = np.histogram(masses, N_MASS_BINS, (MASS_MIN, MASS_MAX))
    bin_centers = (edges[:-1]+edges[1:])/2
    count_errors = np.sqrt(counts)
    bin_width = (MASS_MAX-MASS_MIN)/N_MASS_BINS
    bin_width_mev = 1000*bin_width
    curve_x = np.linspace(MASS_MIN, MASS_MAX, 1200)
    signal_curve, background_curve = components(curve_x, *fit.values)
    signal_curve *= bin_width
    background_curve *= bin_width
    output_path.parent.mkdir(parents=True, exist_ok=True)
    total_curve = signal_curve + background_curve

    fig, ax = plt.subplots(figsize=(9.0, 6.8))

    if args.hatch:
        with plt.rc_context({"hatch.linewidth": 0.65}):
            for component, colour, pattern in (
                (background_curve, "#8bc58b", r"\\"),
                (signal_curve, "#ed9292", "///"),
            ):
                ax.fill_between(curve_x, 0, component, facecolor="none",
                                edgecolor=colour, hatch=pattern, linewidth=0, zorder=1)

    background_line, = ax.plot(
        curve_x,
        background_curve,
        color="tab:green",
        linestyle="--",
        linewidth=2.2,
        label="Exponential background",
        zorder=2,
    )
    signal_line, = ax.plot(
        curve_x,
        signal_curve,
        color="tab:red",
        linestyle="--",
        linewidth=2.2,
        label="Gaussian signal",
        zorder=3,
    )
    total_line, = ax.plot(
        curve_x,
        total_curve,
        color="tab:blue",
        linewidth=2.4,
        label="Gaussian + exponential fit",
        zorder=4,
    )
    data_points = ax.errorbar(
        bin_centers,
        counts,
        xerr=0.5 * bin_width,
        yerr=count_errors,
        fmt="o",
        color="black",
        markerfacecolor="black",
        markersize=4.8,
        linewidth=1.1,
        capsize=1.8,
        label="Data",
        zorder=5,
    )

    ax.set_xlim(MASS_MIN, MASS_MAX)
    upper_candidates = [
        float(np.max(counts + count_errors)),
        float(np.max(total_curve)),
    ]
    ax.set_ylim(0.0, 1.37 * max(upper_candidates))
    ax.set_xlabel(r"$m_{\mathrm{K}^{\pm}\pi^{\mp}}$ [GeV/$c^2$]")
    ax.set_ylabel(rf"Counts / ({bin_width_mev:.1f} MeV/$c^2$)")
    from matplotlib.ticker import MaxNLocator, ScalarFormatter
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 4, 5, 10]))
    scale = ScalarFormatter(useMathText=True, useOffset=False)
    scale.set_powerlimits((3, 3))
    ax.yaxis.set_major_formatter(scale)
    ax.yaxis.get_offset_text().set_fontsize(16)
    ax.minorticks_on()
    ax.tick_params(axis="x", which="major", pad=10)
    ax.tick_params(axis="y", which="major", pad=7)

    labels = [
        "STAR  Au+Au, 0–80%",
        r"$\sqrt{s_{\mathrm{NN}}}=200$ GeV",
        rf"${args.min_d0_pt:g}\leq p_{{\mathrm{{T}},\mathrm{{D}}^0}}\leq {args.max_d0_pt:g}$ GeV/$c$, "
        rf"$|y_{{\mathrm{{D}}^0}}|\leq {args.max_abs_d0_rapidity:g}$",
        rf"anti-$k_{{\mathrm{{T}}}}$, $R={JET_RADIUS:g}$, "
        rf"$|\eta_{{\mathrm{{jet}}}}|\leq {args.max_abs_jet_eta:g}$",
    ]
    if args.min_jet_pt is not None:
        labels.append(rf"${args.min_jet_pt:g}\leq p_{{\mathrm{{T,jet}}}}^{{\mathrm{{reco}}}}"
                      rf"\leq {args.max_jet_pt:g}$ GeV/$c$")
    physics_text = "\n".join(labels)
    ax.text(
        0.035,
        0.965,
        physics_text,
        transform=ax.transAxes,
        ha="left",
        va="top",
        linespacing=1.2,
    )

    ax.legend(
        handles=[data_points, total_line, signal_line, background_line],
        loc="upper right",
        frameon=False,
        handlelength=1.9,
        borderaxespad=0.45,
        labelspacing=0.36, handletextpad=0.55,
    )

    fit_text = "\n".join(
        (
            rf"$\mu={format_mev(mean_value, mean_error)}$ MeV/$c^2$",
            rf"$\sigma={format_mev(sigma_value, sigma_error)}$ MeV/$c^2$",
            rf"$S/\sqrt{{S+B}}={significance:.2f}$",
        )
    )
    ax.text(
        0.615,
        0.665,
        fit_text,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=16.5,
        linespacing=1.2,
    )

    fig.subplots_adjust(left=0.145, right=0.985, bottom=0.145, top=0.975)
    fig.savefig(output_path)
    fig.savefig(output_path.with_suffix(".png"), dpi=300)
    plt.close(fig)

    print("\n========== Integrated D0 invariant-mass fit ==========")
    print(f"Input entries:            {n_input_entries}")
    print(f"Selected candidates:      {n_selected}")
    print(f"Valid / accurate cov.:    {fit.valid} / {fit.fmin.has_accurate_covar}")
    print(f"Mean [GeV/c^2]:           {mean_value:.6f} +/- {mean_error:.6f}")
    print(f"Sigma [GeV/c^2]:          {sigma_value:.6f} +/- {sigma_error:.6f}")
    print(f"Fitted total S:           {n_signal:.2f}")
    print(f"Fitted total B:           {n_background:.2f}")
    print(f"S in mass window:         {signal_in_window:.2f}")
    print(f"B in mass window:         {background_in_window:.2f}")
    print(f"S/sqrt(S+B):              {significance:.2f}")
    print(f"Saved:                     {output_path}")
    print("======================================================")

def main() -> int:
    args = parse_arguments()
    try:
        run_fit(args)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
