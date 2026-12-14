"""Model-only conversion for the angularity panels. No experimental rebinning."""
from pathlib import Path
import tempfile
import os
import numpy as np
import uproot

import make_lido_rcp_from_spectra_v7 as v7


def histogram(edges, y, errors):
    # v17 supports TH1D including variable bin widths and explicit Sumw2.
    from uproot.writing.identify import to_TAxis, to_TH1x
    x = (edges[1:] + edges[:-1]) / 2
    axis = to_TAxis("xaxis", "lambda", len(y), edges[0], edges[-1], edges)
    return to_TH1x(None, "LIDO", np.pad(y, 1), float(len(y)), y.sum(),
                   errors @ errors, x @ y, (x*x) @ y, np.pad(errors**2, 1), axis)


def build(plot, base, output, required):
    base = Path(base)
    objects = {}
    spectra = v7.read_spectra_by_observable(base, None, ["merged_R_0.4_lambda-*.dat"])
    for idx in (5, 1, 2, 3, 4):
        obs = plot.lido_observable_keys[idx]
        name = next((k for k in spectra if v7.root_observable(k) == obs), None)
        if name is None:
            if idx in required:
                raise ValueError(f"Missing LIDO observable {obs} in {base}")
            continue
        data = spectra[name]
        x = data[v7.CENTRALITIES[0]].x
        if not len(x) or not np.isfinite(x).all() or np.any(np.diff(x) <= 0):
            raise ValueError(f"Invalid x values for {obs}")
        edges = v7.edges_for_observable(name, x)
        # v17 uses TH1 centers. Do not silently displace graph points if
        # the fallback in v7 inferred non-midpoint edges.
        if not np.allclose((edges[:-1]+edges[1:])/2, x, rtol=1e-6, atol=1e-12):
            edges = [0.]
            for center in x:
                edges.append(2*center - edges[-1])
            edges = np.asarray(edges)
        if np.any(np.diff(edges) <= 0):
            raise ValueError(f"Specify correct BIN_EDGES for {name} in v7")
        for c, cent in enumerate(v7.CENTRALITIES):
            row = data[cent]
            if len(row.x) != len(x) or not np.allclose(row.x, x, rtol=1e-10, atol=1e-14):
                raise ValueError(f"Mismatched LIDO grids: {row.path}")
            y, err = row.y(), row.stat()
            if not np.isfinite([y, err]).all() or np.any(err < 0):
                raise ValueError(f"Invalid spectrum or errors in {row.path}")
            folder = plot.lido_spectra_dirs[c]
            objects[f"{folder}/h{folder}_{obs}"] = (edges, y, err)
        for tag, folder in plot.lido_rcp_dirs.items():
            i, j = plot.rcp_cent_indices[tag]
            a, b = v7.CENTRALITIES[i], v7.CENTRALITIES[j]
            _, _, ratio, errors = v7.compute_rcp(x, data[a].y(), data[a].stat(),
                data[b].y(), data[b].stat(), v7.NCOLL[a], v7.NCOLL[b])
            # v7 omits undefined graph points. Preserve the full TH1
            # grid with NaN, filtered by v17 before drawing.
            if not np.isfinite(ratio).all():
                print(f"[WARN] {obs}/{tag}: undefined LIDO ratios omitted")
            if not np.isfinite(ratio).any():
                raise ValueError(f"No valid LIDO ratio for {obs}/{tag}")
            objects[f"{folder}/h{folder}_{obs}"] = (edges, ratio, errors)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(output.parent)) as tmp:
        target = Path(tmp) / output.name
        with uproot.recreate(str(target)) as dst:
            for key, values in objects.items():
                dst[key] = histogram(*values)
        with uproot.open(str(target)) as check:
            for key, (edges, y, err) in objects.items():
                h = check[key]
                if not (np.allclose(h.axis().edges(), edges) and np.allclose(h.values(), y, equal_nan=True)
                        and np.allclose(h.errors()[np.isfinite(err)], err[np.isfinite(err)])):
                    raise ValueError(f"ROOT readback mismatch for {key}")
        os.replace(str(target), str(output))
    print(f"[LIDO] {base} -> {output} ({len(objects)} histograms)")
    return output
