#!/usr/bin/env python3
"""Use v17 for one D0 interval or both intervals and their comparison."""
import argparse
import subprocess
import sys
import importlib.util
from pathlib import Path
from contextlib import ExitStack


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root-file', required=True)
    parser.add_argument('--root-file-5-10')
    parser.add_argument('--d0-min', type=int, choices=[1,5], default=1)
    parser.add_argument('--plotter', required=True)
    parser.add_argument('--output-dir', required=True)
    parser.add_argument('--test-only', action='store_true')
    parser.add_argument('--run-1-10', type=Path)
    parser.add_argument('--run-5-10', type=Path)
    args = parser.parse_args()
    if bool(args.run_1_10) != bool(args.run_5_10):
        parser.error('Supply both --run-1-10 and --run-5-10')
    if args.root_file_5_10 and args.d0_min != 1:
        parser.error('With both files, --root-file is the 1--10 result')
    spec = importlib.util.spec_from_file_location('final_plot_v17', args.plotter)
    plot = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(plot)
    if plot.uproot is None:
        raise RuntimeError("Final plots require uproot (python3 -m pip install uproot).")
    plot.Method = 'ICS'
    plot.SHOW_EDGE_BINS = {}    
    if args.test_only: plot.PRELIMINARY_LABEL = 'TEST ONLY'
    plot.VERSION_TAG = '_v9'
    output = Path(args.output_dir)
    ranges = [{'key': str(args.d0_min)+'_10', 'root_path': Path(args.root_file)}]
    if args.root_file_5_10:
        ranges.append({'key':'5_10', 'root_path':Path(args.root_file_5_10)})
    with ExitStack() as stack:
        for item in ranges:
            source = stack.enter_context(plot.uproot.open(str(item['root_path'])))
            item['file'] = source
            item['lido_file'] = None
            for name in ('l11','l15','l21','l31','l051'):
                for key in (name, 'rcp_'+name+'_5_20'):
                    if key not in source:
                        raise RuntimeError('Missing final-result directory: '+key)
                    tags = plot.rcp_tags.values() if key.startswith('rcp_') else plot.cent_tags
                    for tag in tags:
                        if not any(key+'/'+prefix+tag in source for prefix in ('g_value_stat_', 'h_value_stat_')):
                            raise RuntimeError('Missing statistical result: '+key+'/'+tag)
                        if key+'/g_value_syst_'+tag not in source and not all(
                                key+'/'+prefix+tag in source for prefix in ('h_syst_down_abs_', 'h_syst_up_abs_')):
                            raise RuntimeError('Missing systematic result: '+key+'/'+tag)
        for item in ranges:
            plot.d0_pt_range_label = plot.D0_PT_RANGE_LABELS[item['key']]
            folder = output/plot.D0_PT_RANGE_OUTPUT_DIRS[item['key']]
            plot.run_range_output_suite(item['file'], folder, folder/'AllGraphs',
                                        show_lido_model=False, show_lido_spectra=False)
        if len(ranges)==2:
            plot.plot_d0_pt_range_comparison_panel(
                ranges, output/'results_spectra_D0Pt_comparison_panel_v9.pdf',
                all_graphs_dir=output/'AllGraphs', show_lido_spectra=False)
    required = [output/plot.D0_PT_RANGE_OUTPUT_DIRS[item['key']]/(name+'_v9.pdf')
                for item in ranges for name in ('results','results_by_centrality','results_RCP',
                                                'results_RCP_overlay','results_spectra_RCP_panel')]
    if len(ranges)==2: required.append(output/'results_spectra_D0Pt_comparison_panel_v9.pdf')
    for path in required:
        if not path.is_file() or path.stat().st_size<100:
            raise RuntimeError('Missing/empty plot: '+str(path))
        with path.open('rb') as f:
            if f.read(5)!=b'%PDF-': raise RuntimeError('Invalid PDF: '+str(path))
    if args.run_1_10:
        subprocess.run([sys.executable, str(Path(__file__).with_name('run_paired_reports.py')),
            '--run-1-10', str(args.run_1_10), '--run-5-10', str(args.run_5_10),
            '--output-dir', str(output)], check=True)
    print('FINAL_PLOTS_OK: '+str(output))


if __name__ == '__main__':
    main()
