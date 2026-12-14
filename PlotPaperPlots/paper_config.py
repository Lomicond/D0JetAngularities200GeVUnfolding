"""Shared configuration for paper figures (Python >= 3.8)."""
import argparse
import json
import re
from pathlib import Path

ALPHAS = {0.5: 5, 1: 1, 1.5: 2, 2: 3, 3: 4}
CENT = {"0-10": 0, "10-40": 1, "40-80": 2}
RATIOS = {"0-10/10-40": "0/1", "0-10/40-80": "0/2", "10-40/40-80": "1/2"}
RANGES = ("1_10", "5_10")


def unique(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate key {key}")
        result[key] = value
    return result


def read_config():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--config", type=Path,
                        default=Path(__file__).with_name("paper_plots.json"))
    path = parser.parse_known_args()[0].config
    try:
        cfg = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
        for key in ("run", "run_5_10"):
            if cfg.get(key):
                cfg[key] = Path(cfg[key]).expanduser()
        return cfg
    except (OSError, ValueError, TypeError) as e:
        parser.error(f"{path}: {e}")


def mapped(seq, mapping, label, empty=False):
    if not isinstance(seq, list) or not (seq or empty) or any(
            isinstance(k, bool) or k not in mapping for k in seq) or len(set(seq)) != len(seq):
        raise ValueError(f"Invalid {label}: {seq}. Choices: {list(mapping)}")
    return [mapping[k] for k in seq]


def panel_config(cfg):
    panels = cfg["panels"]
    figures, rows, ratios = {}, {}, {}
    for name, spec in panels.items():
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", name):
            raise ValueError(f"Invalid panel filename {name}")
        interval = spec["range"]
        if interval not in RANGES + ("both",):
            raise ValueError(f"Invalid range in {name}")
        comp = interval == "both"
        extra = set(spec) - {"range", "alphas", "complement_of", "centralities" if comp else "rcp"}
        if extra:
            raise ValueError(f"Unexpected keys in {name}: {extra}")
        if "complement_of" in spec:
            other = panels.get(spec["complement_of"], {})
            if "alphas" in spec or "alphas" not in other or other["range"] != interval:
                raise ValueError(f"{name}: complement_of needs an explicit panel in the same range")
            alphas = [a for a in ALPHAS if a not in other["alphas"]]
        else:
            alphas = spec["alphas"]
        variables = mapped(alphas, ALPHAS, name)
        figures[name] = (RANGES if comp else (interval,), variables)
        if comp:
            rows[name] = mapped(spec.get("centralities", list(CENT)), CENT, name)
        else:
            ratios[name] = mapped(spec.get("rcp", cfg["rcp"]), RATIOS, name, empty=True)
    mapped(cfg["default_panels"], figures, "default_panels")
    return figures, rows, ratios


def drop_rules(cfg, plot):
    rules = {}
    by_alpha = {str(a): plot.spectrum_job_dir[i] for a, i in ALPHAS.items()}
    for key, values in cfg["drop_last"].items():
        if key not in RANGES:
            raise ValueError(f"Unknown drop_last interval {key}")
        rules[key] = {}
        for alpha, n in values.items():
            if alpha != "all" and alpha not in by_alpha or type(n) is not int or n < 0:
                raise ValueError(f"Bad drop_last rule: {key}/{alpha}={n}")
            rules[key][by_alpha.get(alpha, alpha)] = n
    return rules
