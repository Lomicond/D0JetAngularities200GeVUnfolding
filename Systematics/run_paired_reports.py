#!/usr/bin/env python3
"""Plot completed 1--10 and 5--10 tables side by side; no ROOT or MC access."""
import argparse
import csv
import importlib.util
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

CENTS = ['0–10%', '10–40%', '40–80%']
MODES = ['center', 'linear', 'exponential']
ALPHA = {'l10': 0, 'l051': .5, 'l11': 1, 'l15': 1.5, 'l21': 2, 'l31': 3}


def read_table(path):
    with path.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    if not rows:
        raise RuntimeError('Empty table: ' + str(path))
    return rows


def exponents(label):
    return tuple(ALPHA[x] for x in label.split('_')[1:])


def label_text(label):
    return ', '.join('%g' % a for a in exponents(label))


def match_axes(axes):
    low = min(ax.get_ylim()[0] for ax in axes)
    high = max(ax.get_ylim()[1] for ax in axes)
    for ax in axes:
        ax.set_ylim(low, high)


def save_page(pdf, fig, output, name, png):
    pdf.savefig(fig)
    if png:
        folder = output/'png'
        folder.mkdir(exist_ok=True)
        fig.savefig(folder/(name+'.png'), dpi=160)
    plt.close(fig)


def diagnostics(runs, out, args):
    spec = importlib.util.spec_from_file_location('diagnostics', Path(__file__).with_name('plot_systematics_combiner_diagnostics_v9.py'))
    d = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(d)
    groups, details = [], []
    for run, tag in zip(runs, ('1_10', '5_10')):
        folder = run/'Systematics'/('Combined_'+tag)
        rows = read_table(folder/'final_systematics.tsv')
        # Display-only filtering, using the original bin IDs in the TSV.
        rows = [r for r in rows if r.get('bin') not in args.exclude_bins]
        groups.append(d.group_by_job_cent(rows))
        dr = read_table(folder/'barlow_details.tsv')
        dr = [r for r in dr if r.get('bin') not in args.exclude_bins]
        details.append(d.group_details(d.filter_jetsreco_details(dr)))
    for name, components in [('systematics_subtotals', d.SET_COMPONENTS),
                             ('systematics_unfolding', d.UNFOLDING_BREAKDOWN_COMPONENTS)]:
        with PdfPages(out/(name+'_both.pdf')) as pdf:
            for page, key in enumerate(sorted(set(groups[0]) | set(groups[1]))):
                fig, axes = plt.subplots(1, 2, figsize=(18, 6))
                for i, ax in enumerate(axes):
                    rows = groups[i].get(key, [])
                    ok = d.plot_component_collection(rows, components, None, None,
                        args.side, args.x_mode, 'Systematic uncertainty [%]', '', 0, 160, ax=ax)
                    ax.set_title(('D0 1–10' if i == 0 else 'D0 5–10') + '\n' + ax.get_title())
                    if not ok:
                        ax.text(.5, .5, 'No available values', transform=ax.transAxes, ha='center')
                match_axes(axes)
                fig.tight_layout()
                save_page(pdf, fig, out, name+'_%03d' % page, args.png)
    if not args.skip_barlow:
        with PdfPages(out/'jetsreco_barlow_both.pdf') as pdf:
            for page, key in enumerate(sorted(set(details[0]) | set(details[1]))):
                fig, axes = plt.subplots(3, 2, figsize=(19, 11), sharex='col')
                for i in range(2):
                    ok = d.plot_barlow_one(details[i].get(key, []), None, None,
                                          args.x_mode, 0, 160, axes=axes[:, i])
                    axes[0, i].set_title(('D0 1–10' if i == 0 else 'D0 5–10')+'\n'+axes[0, i].get_title())
                    if not ok:
                        axes[0, i].text(.5,.5,'No Barlow details',transform=axes[0,i].transAxes)
                for pair in axes:
                    match_axes(pair)
                fig.tight_layout()
                save_page(pdf, fig, out, 'barlow_%03d' % page, args.png)


def radii(runs, out, args):
    tables, selected = [], []
    for run, tag in zip(runs, ('1_10','5_10')):
        folder = run/'Systematics'/('EffectiveRadius_'+tag)
        rows = read_table(folder/'all_results.tsv')
        lookup = {(r['job_label'], int(r['centrality']), r['mode']): r for r in rows}
        if len(lookup) != len(rows):
            raise RuntimeError('Duplicate derived results: '+str(folder))
        tables.append(lookup)
        # effective_radii.tsv contains the selected centroid, including its mode.
        modes = {r['mode'] for r in read_table(folder/'effective_radii.tsv')}
        if len(modes) != 1:
            raise RuntimeError('Ambiguous selected centroid: '+str(folder))
        selected.append(next(iter(modes)))
    if set(tables[0]) != set(tables[1]):
        raise RuntimeError('Derived result keys differ between ranges; cannot pair tables')
    labels = sorted({k[0] for k in tables[0]}, key=lambda l: (l.split('_')[0], exponents(l)))
    colors = {'center':'#343434', 'linear':'#0072B2', 'exponential':'#D55E00'}
    markers = {'center':'o', 'linear':'s', 'exponential':'^'}
    with PdfPages(out/'effective_radii_centrality_both.pdf') as pdf:
        focus = ['radius_l11_l051', 'radius_l15_l051']
        for page, label in enumerate(focus + [l for l in labels if l not in focus]):
            fig, axes = plt.subplots(1,2,figsize=(12,5.5))
            for i, ax in enumerate(axes):
                method = selected[i]
                rows = [tables[i][label,c,method] for c in range(3)]
                x = np.arange(3)
                y = [float(r['nominal_value']) for r in rows]
                ax.errorbar(x,y,yerr=[float(r['total_syst_sym_abs']) for r in rows],
                            fmt='none',ecolor='#becddd',elinewidth=10,label='Systematic (sym.)')
                ax.errorbar(x,y,yerr=[float(r['stat_abs']) for r in rows],
                            fmt=markers[method],color=colors[method],capsize=3,label=method+'; stat.')
                for offset, other in zip((-.15,.15),[m for m in MODES if m != method]):
                    ax.plot(x+offset,[float(tables[i][label,c,other]['nominal_value']) for c in range(3)],
                            linestyle='none',marker=markers[other],color=colors[other],markersize=4,
                            label=other+' (values only)')
                ax.set_xticks(x); ax.set_xticklabels(CENTS); ax.set_xlim(-.45,2.45)
                ax.set_xlabel('Centrality'); ax.grid(axis='y',alpha=.25)
                ax.set_title(('D0 1–10' if i == 0 else 'D0 5–10')+' GeV/c')
                ax.legend(fontsize=8)
            title = ('Effective radius (alpha, beta) = ' if label.startswith('radius_') else 'Mean angularity, alpha = ')+label_text(label)
            fig.suptitle(title)
            axes[0].set_ylabel('Effective radius' if label.startswith('radius_') else 'Mean angularity')
            match_axes(axes); fig.tight_layout(rect=(0,0,1,.95))
            save_page(pdf,fig,out,'centrality_'+label,args.png)
    # Wide TSV and PDF tables: identical row identities, independent range columns.
    wide = []
    with PdfPages(out/'effective_radii_tables_both.pdf') as pdf:
        for kind in ('mean_', 'radius_'):
            subset = [l for l in labels if l.startswith(kind)]
            for start in range(0,len(subset),3):
                fig, axes = plt.subplots(1,2,figsize=(22,8.3))
                for i, ax in enumerate(axes):
                    cells = []
                    for label in subset[start:start+3]:
                        for mode in MODES:
                            values=[]
                            for c in range(3):
                                r=tables[i][label,c,mode]
                                values.append('%.5g ± %.3g ± %.3g' % tuple(float(r[k]) for k in ('nominal_value','stat_abs','total_syst_sym_abs')))
                            cells.append([label_text(label),mode]+values)
                    ax.axis('off'); ax.set_title(('D0 1–10' if i==0 else 'D0 5–10')+' GeV/c')
                    tab=ax.table(cellText=cells,colLabels=['alpha, beta' if kind=='radius_' else 'alpha','Centroid']+CENTS,
                                 cellLoc='center',colWidths=[.09,.12,.263,.263,.263],bbox=[0,.12,1,.8])
                    tab.auto_set_font_size(False); tab.set_fontsize(8)
                fig.suptitle(('Effective radii' if kind=='radius_' else 'Mean angularities')+': value ± statistical ± systematic (sym.)')
                fig.tight_layout(rect=(0,0,1,.95)); pdf.savefig(fig); plt.close(fig)
    for label,c,mode in sorted(tables[0]):
        row=dict(observable=label,centrality=CENTS[c],centroid=mode)
        for i, tag in enumerate(('1_10','5_10')):
            r=tables[i][label,c,mode]
            for k in ('nominal_value','stat_abs','total_syst_sym_abs','total_syst_down_abs','total_syst_up_abs'):
                row[k+'_'+tag]=r[k]
        wide.append(row)
    with (out/'derived_results_both.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(wide[0]),delimiter='\t');w.writeheader();w.writerows(wide)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run-1-10',type=Path,required=True)
    p.add_argument('--run-5-10',type=Path,required=True)
    p.add_argument('--output-dir',type=Path)
    p.add_argument('--side',choices=['sym','down','up'],default='sym')
    p.add_argument('--x-mode',choices=['center','bin'],default='center')
    p.add_argument('--exclude-bins',default='',help='Display-only bin IDs, comma separated; default ALL bins. Does not alter means/radii.')
    p.add_argument('--skip-barlow',action='store_true')
    p.add_argument('--png',action='store_true',help='Also save PNG plots')
    args=p.parse_args();args.exclude_bins=set(filter(None,args.exclude_bins.split(',')))
    runs=[args.run_1_10.resolve(),args.run_5_10.resolve()]
    for run, expected in zip(runs,([1,10],[5,10])):
        manifest=json.loads((run/'manifest.json').read_text())
        if manifest['D0_range']!=expected:
            raise RuntimeError('Unexpected D0 range: '+str(run))
    out=(args.output_dir or runs[0]/'FinalPlotsBoth').resolve()/'Reports'
    out.mkdir(parents=True,exist_ok=True)
    test_only = any(json.loads((run/'Systematics'/('EffectiveRadius_'+tag)/'metadata.json').read_text()).get('test_only', False)
                    for run, tag in zip(runs, ('1_10','5_10')))
    if test_only:
        original_savefig = PdfPages.savefig
        def marked_savefig(pdf, figure=None, **kwargs):
            figure = figure or plt.gcf()
            figure.text(.995,.005,'TEST ONLY',ha='right',color='crimson',fontsize=10)
            return original_savefig(pdf,figure,**kwargs)
        PdfPages.savefig = marked_savefig
    radii(runs,out,args)
    diagnostics(runs,out,args)
    (out/'report_inputs.json').write_text(json.dumps(dict(runs=[str(r) for r in runs],
        excluded_display_bins=sorted(args.exclude_bins),barlow=not args.skip_barlow,test_only=test_only,
        note='No recomputation. Statistical errors retain the MC correlation approximation.'),indent=2)+'\n')
    print('PAIRED_REPORTS_OK: '+str(out))


if __name__=='__main__':
    main()
