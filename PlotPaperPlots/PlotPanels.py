#!/usr/bin/env python3
"""Render selected paper figures using the project's current v17 plotter.
bash PlotPaperPlots/run_plot.sh PlotPanels.py --run FinalRuns/RUN_ID
Add --only L0512 L12_510 to select panels, --show-lido to require both models.
"""
import argparse
from contextlib import ExitStack
import importlib.util
from pathlib import Path
import sys

PROJECT = Path(__file__).resolve().parents[1]
PLOTTER = PROJECT / "Systematics/finalPlot_from_systematics_root_v17_lido_spectra.py"

from paper_config import read_config, panel_config, drop_rules, ALPHAS


def arguments(cfg, figures):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--config", type=Path)
    p.add_argument("--list", action="store_true", help="List resolved panels without loading ROOT")
    p.add_argument("--run", type=Path, default=cfg.get("run"), help="1-10 run directory")
    p.add_argument("--run-5-10", type=Path, default=cfg.get("run_5_10"), help="default: RUN_D0Pt_5_10")
    p.add_argument("--only", nargs="+", choices=list(figures), default=cfg["default_panels"])
    p.add_argument("--output-dir", type=Path, help="default: RUN/PaperPlots")
    p.add_argument("--root-file", type=Path, help="override 1-10 data file")
    p.add_argument("--root-file-5-10", type=Path)
    p.add_argument("--plotter", type=Path, default=PLOTTER)
    p.add_argument("--lido-root-file", type=Path)
    p.add_argument("--lido-root-file-5-10", type=Path)
    p.add_argument("--lido-dir", type=Path, help="1-10 LIDO directory with 0-10, 10-40, 40-80")
    p.add_argument("--lido-dir-5-10", type=Path, help="5-10 LIDO directory")
    model = p.add_mutually_exclusive_group()
    model.add_argument("--show-lido", action="store_true", help="require LIDO for selected RCP panels")
    model.add_argument("--no-lido", action="store_true", help="disable LIDO even if files exist")
    p.add_argument("--drop-last", action="append", default=[], metavar="RANGE[:OBS]=N",
                   help="Repeatable, e.g. 1_10=1  or  5_10:l21=3 (overrides range default)")
    p.add_argument("--narrow-sys-pt", type=float, default=cfg["narrow_sys_pt"],
                   help="Systematic bar width in points for very narrow bins, 0 for original")
    p.add_argument("--all-bins", action="store_true", help="override v17 edge-bin hiding")
    p.add_argument("--preliminary", action="store_true", help="include the v17 preliminary label")
    p.add_argument("--no-preliminary", action="store_false", dest="preliminary")
    p.set_defaults(preliminary=cfg["preliminary"])
    args = p.parse_args()
    if not args.list and not args.run:
        p.error("Supply --run or set run in paper_plots.json")
    if cfg["lido"] not in ("auto", "on", "off"):
        p.error("lido must be auto, on or off")
    if not args.show_lido and not args.no_lido:
        args.show_lido = cfg["lido"] == "on"
        args.no_lido = cfg["lido"] == "off"
    return args


def require_data(plot, source, variable, tag, ratio=False):
    key = (plot.rcp_job_dir if ratio else plot.spectrum_job_dir)[variable]
    def has(prefix):
        return key + "/" + prefix + tag in source
    if not (has("g_value_stat_") or has("h_value_stat_")):
        raise ValueError(f"Missing statistical result for {key}/{tag}")
    if not (has("g_value_syst_") or (has("h_syst_down_abs_") and has("h_syst_up_abs_"))):
        raise ValueError(f"Missing systematic result for {key}/{tag}")


def main():
    cfg = read_config()
    figures, rows, ratios = panel_config(cfg)
    args = arguments(cfg, figures)
    if args.list:
        for name, (keys, indices) in figures.items():
            mark = "*" if name in args.only else " "
            print(mark, name, keys, "alpha =", [a for i in indices for a in ALPHAS if ALPHAS[a] == i])
        return
    spec = importlib.util.spec_from_file_location("paper_v17", args.plotter)
    plot = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(plot)
    if plot.uproot is None:
        raise RuntimeError("Missing uproot")
    selected = list(dict.fromkeys(args.only))
    one = args.run.expanduser()
    runs = {"1_10": one, "5_10": args.run_5_10 or one.with_name(one.name + "_D0Pt_5_10")}
    files = {"1_10": args.root_file, "5_10": args.root_file_5_10}
    models = {"1_10": args.lido_root_file, "5_10": args.lido_root_file_5_10}
    dirs = {"1_10": args.lido_dir, "5_10": args.lido_dir_5_10}
    defaults = {"1_10": plot.DEFAULT_LIDO_ROOT_FILE, "5_10": plot.DEFAULT_LIDO_ROOT_FILE_5_10}
    out = args.output_dir or one / "PaperPlots"
    if not hasattr(plot, "DROP_LAST_BY_RANGE"):
        raise RuntimeError("Apply the included v17 patch before running PlotPanels.py")
    if not 0 <= args.narrow_sys_pt <= 100:
        raise ValueError("Invalid --narrow-sys-pt")
    plot.NARROW_SYS_PT = args.narrow_sys_pt
    plot.DROP_LAST_BY_RANGE = drop_rules(cfg, plot)
    if args.all_bins:
        if args.drop_last:
            raise ValueError("Use either --all-bins or --drop-last")
        plot.SHOW_EDGE_BINS = {}
        plot.DROP_LAST_BY_RANGE = {}
    for entry in sorted(args.drop_last, key=lambda x: ":" in x):
        target, _, count = entry.partition("=")
        selection, _, obs = target.partition(":")
        if selection not in runs or not count.isdecimal() or (obs and obs not in plot.spectrum_job_dir.values()):
            raise ValueError(f"Bad --drop-last {entry}, expected 5_10=2 or 5_10:l21=3")
        if not obs:
            plot.DROP_LAST_BY_RANGE[selection] = {}
        plot.DROP_LAST_BY_RANGE.setdefault(selection, {})[obs or "all"] = int(count)
    print("Trailing bins:", plot.DROP_LAST_BY_RANGE, "Narrow systematic bar (pt):", plot.NARROW_SYS_PT)
    plot.SHOW_PRELIMINARY_LABEL = args.preliminary
    inputs = {}
    with ExitStack() as stack:
        for key, run in runs.items():
            relevant = [n for n in selected if key in figures[n][0]]
            if not relevant:
                continue
            path = files[key] or run / "Systematics" / ("Combined_" + key) / ("final_systematics_" + key + ".root")
            if "TEST_ONLY" in path.name:
                plot.SHOW_PRELIMINARY_LABEL = True
                plot.PRELIMINARY_LABEL = "TEST ONLY"
            print(f"[{key}] Data {path}")
            source = stack.enter_context(plot.uproot.open(str(path)))
            model = None
            if not args.no_lido and any(n not in rows for n in relevant):
                if models[key] and dirs[key]:
                    raise ValueError(f"Specify either a model directory or a ROOT file for {key}")
                base = dirs[key] or PROJECT / "Systematics" / "LIDO" / key
                mp = models[key] or PROJECT / defaults[key]
                if not models[key] and (dirs[key] or base.is_dir()):
                    from lido_inputs import build
                    required = {v for n in relevant if n not in rows for v in figures[n][1]}
                    mp = build(plot, base, out / "LIDO" / Path(defaults[key]).name, required)
                if mp.is_file():
                    print(f"[{key}] LIDO {mp}")
                    model = stack.enter_context(plot.uproot.open(str(mp)))
                elif args.show_lido or models[key]:
                    raise FileNotFoundError(f"Missing {mp}. Put LIDO spectra under {base}")
                else:
                    print(f"[WARN] No LIDO file at {mp}, drawing data only", file=sys.stderr)
            inputs[key] = dict(key=key, file=source, root_path=path, lido_file=model)
            for name in relevant:
                for v in figures[name][1]:
                    for c in (rows[name] if name in rows else range(3)):
                        require_data(plot, source, v, plot.cent_tags[c])
                    if name not in rows:
                        for ratio in ratios[name]:
                            require_data(plot, source, v, plot.rcp_tags[ratio], True)
                        if model is not None:
                            if any(plot.get_lido_spectrum_result(model, c, v) is None for c in range(3)) or any(
                                    plot.get_lido_model_result(model, r, v) is None for r in ratios[name]):
                                raise ValueError(f"Incomplete LIDO input for {key}, variable {v}")
        for name in selected:
            keys, variables = figures[name]
            pdf = out / (name + ".pdf")
            if name in rows:
                plot.D0_PT_COMPARISON_PANEL_ANGULARITIES = variables
                plot.D0_PT_COMPARISON_PANEL_CENTRALITIES = rows[name]
                plot.plot_d0_pt_range_comparison_panel([inputs[k] for k in keys], pdf,
                                                        show_lido_spectra=False)
            else:
                item = inputs[keys[0]]
                plot.d0_pt_range_label = plot.D0_PT_RANGE_LABELS[keys[0]]
                plot.COMBINED_PANEL_VARIABLES = variables
                plot.COMBINED_PANEL_RCP_SELECTION = ratios[name]
                model = item["lido_file"]
                plot.plot_combined_spectra_rcp_panel(item["file"], pdf, lido_f=model,
                    show_lido_spectra=model is not None, show_lido_rcp=model is not None)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as exc:
        sys.exit(f"ERROR: {exc}")
