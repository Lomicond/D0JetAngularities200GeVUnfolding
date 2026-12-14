#!/usr/bin/env python3
"""Standalone centrality diagnostic for run_effective_radii.py (Python 3.8+).

Usage: python3 radius_centrality.py FinalRuns/RUN
The sibling RUN_D0Pt_5_10 is used if present. No ROOT files are read.
Dependencies: numpy, scipy, matplotlib. See --help for options.

Each group_rule is an independent source. A source's three vectors of
signed shifts over matching variations are normalized to unit length
(uncentered cosine, not Pearson). Their Gram matrix is a model of correlation,
not an empirical sampling covariance. Single variations imply perfect
(anti)correlation where nonzero. We use saved symmetric group uncertainties
and rescale the summed covariance to the exact saved total uncertainties.
Only the 'paired' scenario uses this model. p-values assume fixed Gaussian
covariances and independent statistical errors across the three centralities.
"""
import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.special import log_ndtr
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

CENT = ['0–10%', '10–40%', '40–80%']
ALPHA = dict(l10='0', l051='0.5', l11='1', l15='1.5', l21='2', l31='3')
FOCUS = ['radius_l11_l051', 'radius_l15_l051']
MODES = ['center', 'linear', 'exponential']


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def numbers(values):
    a = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(a)):
        raise ValueError('Nonfinite input: '+str(values))
    return a


def fit(y, cov):
    # GLS fit of one unknown constant, hence 3-1=2 degrees of freedom.
    np.linalg.cholesky(cov)
    w = np.linalg.solve(cov, np.ones(3))
    c = float(w @ y / w.sum())
    r = y - c
    q = max(0., float(r @ np.linalg.solve(cov, r)))
    logp = -q/2.  # exact chi-square survival for 2 dof
    z = brentq(lambda x: log_ndtr(-x) + np.log(2.) - logp, 0., np.sqrt(q)+2.)
    d = np.array([1., 0., -1.])
    err = np.sqrt(d @ cov @ d)
    return dict(constant=c, constant_err=1/np.sqrt(w.sum()), chi2=q, ndf=2,
                p_flat=np.exp(logp), log10_p=logp/np.log(10.), sigma_two_sided=z,
                central_minus_peripheral=d @ y, difference_err=err,
                difference_z_signed=(d @ y)/err)


def correlation(cov):
    s = np.sqrt(np.diag(cov))
    den = np.outer(s, s)
    return np.divide(cov, den, out=np.full_like(cov, np.nan), where=den > 0)


def source_covariance(shifts, errors):
    # Rows are centralities, columns are matched variations from ONE source.
    n = np.linalg.norm(shifts, axis=1)
    if np.any((n == 0) & (errors > 0)):
        raise ValueError('Positive group uncertainty without signed shifts')
    scale = np.divide(errors, n, out=np.zeros(3), where=n > 0)
    a = shifts * scale[:, None]
    return a @ a.T


def rules(folder, mode):
    cfg = json.loads((folder/('combiner_'+mode+'.json')).read_text())
    groups = {g['name']: g for g in cfg['groups']}
    total = cfg['total']
    method = total.get('combine_groups', 'quadrature')
    names = total.get('include_groups') or list(groups)
    if method not in ('mixed', 'quadrature') or len(set(names)) != len(names):
        raise ValueError('Expected independent source groups in '+str(folder))
    for name in names:
        g = groups[name]
        how = g.get('total_mode') or g.get('correlation') or total.get('default_group_mode','quadrature')
        if method == 'mixed' and how not in ('quadrature','uncorrelated','uncorr','quad'):
            raise ValueError('Unsupported group combination: '+name+' '+how)
    return names


def analyze(rows, groups, names):
    if set(rows) != {0, 1, 2}:
        raise ValueError('Expected exactly centralities 0,1,2')
    def column(k):
        return numbers([rows[c][k] for c in range(3)])
    y, stat, syst = map(column, ('nominal_value', 'stat_abs', 'total_syst_sym_abs'))
    if np.any(stat <= 0) or np.any(syst < 0) or np.any(y <= 0):
        raise ValueError('Check nominal radii or uncertainties')
    source_matrices = {}
    shifts = []
    for name in names:
        key = re.sub('[^a-z0-9]+','_',name.lower().replace('%','pct')).strip('_')
        sigma = column(key+'_sym_pct') * y / 100.
        entries = groups[name]
        if not entries or not np.all(column(key+'_n') == len(entries)) or np.any(sigma < 0):
            raise ValueError('Missing or inconsistent variation count: '+name)
        vectors = []
        for identity, triple in sorted(entries.items()):
            if set(triple) != {0,1,2}:
                raise ValueError('Unmatched variation: '+str(identity))
            if not np.allclose(numbers([triple[c]['nominal_value'] for c in range(3)]),y,
                               rtol=1e-7, atol=1e-14):
                raise ValueError('Details and results disagree: '+name)
            used = numbers([triple[c]['used_diff_pct'] for c in range(3)])
            raw = numbers([triple[c]['raw_diff_pct'] for c in range(3)])
            vectors.append(used)
            shifts.append((name,identity,raw*y/100.,used*y/100.))
        source_matrices[name] = source_covariance(np.array(vectors).T, sigma)
    raw_cov = sum(source_matrices.values())
    s = np.sqrt(np.diag(raw_cov))
    if np.any((s == 0) & (syst > 0)):
        raise ValueError('Cannot reproduce systematic diagonal')
    factor = np.divide(syst, s, out=np.ones(3), where=s > 0)
    cov = raw_cov * np.outer(factor, factor)
    if not np.allclose(np.diag(cov),syst**2,rtol=1e-9,atol=1e-22):
        raise ValueError('Inconsistent systematic diagonal')
    st = np.diag(stat**2)
    models = dict(stat=st, independent=st+np.diag(syst**2), paired=st+cov)
    fits = {name:fit(y,v) for name,v in models.items()}
    return y, stat, syst, cov, fits, shifts, factor


def draw(pdf, title, result):
    y, stat, syst, cov, fits, shifts, factor = result
    fig, (ax, mat) = plt.subplots(1,2,figsize=(11,5.6),gridspec_kw={'width_ratios':[1.35,1]})
    fig.subplots_adjust(left=.09,right=.96,top=.81,bottom=.32,wspace=.31)
    fig.suptitle(title,fontsize=15,y=.96)
    x = np.arange(3)
    ax.errorbar(x,y,yerr=syst,fmt='none',ecolor='#b4cde4',elinewidth=15,label='Systematic')
    ax.errorbar(x,y,yerr=stat,fmt='o',color='#17314b',capsize=4,label='Statistical')
    ax.axhline(fits['paired']['constant'],ls='--',color='#b85a16',label='Constant fit (paired)')
    ax.set_xticks(x)
    ax.set_xticklabels(CENT)
    ax.set_xlim(-.45,2.45)
    ax.set_ylabel(r'$R_{\mathrm{eff}}$')
    ax.grid(axis='y',alpha=.25)
    ax.legend(fontsize=8,loc='best')
    rho = correlation(cov)
    mat.imshow(rho,vmin=-1,vmax=1,cmap='RdBu_r')
    mat.set_title('Systematic correlation model',fontsize=11)
    mat.set_xticks(x)
    mat.set_yticks(x)
    mat.set_xticklabels(CENT)
    mat.set_yticklabels(CENT)
    for i,j in np.ndindex(3,3):
        v = rho[i,j]
        mat.text(j,i,format(v,'.3f') if np.isfinite(v) else 'n/a',
                 ha='center',va='center',color='white' if abs(v)>.58 else '#162534')
    table = [['Uncertainties','Constant','χ² / 2 dof','p (flat)','Z (two-sided)','Central − peripheral']]
    for name,f in fits.items():
        table.append([dict(stat='Stat. only',independent='Stat. + independent syst.',paired='Stat. + paired syst.')[name],
                      '%.5f'%f['constant'],'%.3f'%f['chi2'],'%.4g'%f['p_flat'],
                      '%.2f'%f['sigma_two_sided'],'%+.5f ± %.5f'%(f['central_minus_peripheral'],f['difference_err'])])
    bottom=fig.add_axes([.04,.025,.92,.21])
    bottom.axis('off')
    t=bottom.table(cellText=table,cellLoc='center',bbox=[0,0,1,1],colWidths=[.235,.12,.12,.11,.15,.265])
    t.auto_set_font_size(False)
    t.set_fontsize(9)
    for (i,j),cell in t.get_celld().items():
        cell.set_edgecolor('white')
        cell.set_facecolor(['#d0e1ec','#f2f6f9','#f2f6f9','#fcebdc'][i])
    pdf.savefig(fig)
    plt.close(fig)


def run(folder, out, mode, pairs, pdf, tables):
    meta = json.loads((folder/'metadata.json').read_text())
    tag = '_'.join(map(str,meta['D0_range']))
    if tag not in ('1_10','5_10'):
        raise ValueError('Unexpected D0 range '+tag)
    test = bool(meta.get('test_only',False))
    results = defaultdict(dict)
    details = defaultdict(lambda:defaultdict(lambda:defaultdict(dict)))
    for r in read(folder/'all_results.tsv'):
        if not r['job_label'].startswith('radius_'):
            continue
        key = (r['mode'],r['job_label'])
        c = int(r['centrality'])
        if c in results[key]:
            raise ValueError('Duplicate result '+str(key))
        results[key][c] = r
    for r in read(folder/'barlow_details.tsv'):
        if not r['job_label'].startswith('radius_'):
            continue
        key = (r['method'],r['job_label'])
        ident = tuple(r[k] for k in ('source_group','source_name','variation_name','variation_code'))
        dest = details[key][r['group_rule']][ident]
        c = int(r['centrality'])
        if c in dest:
            raise ValueError('Duplicate variation '+str((key,ident,c)))
        dest[c] = r
    labels = sorted({k[1] for k in results})
    if not labels:
        raise ValueError('No radii in '+str(folder))
    chosen = pairs or [l for l in FOCUS if l in labels]+[l for l in labels if l not in FOCUS]
    for m in (MODES if mode=='all' else [mode or meta['selected_centroid']]):
        names = rules(folder,m)
        for label in chosen:
            base=dict(D0=tag,mode=m,job_label=label,test_only=test)
            try:
                result = analyze(results[m,label], details[m,label], names)
            except (ValueError, KeyError) as exc:
                raise ValueError(str(base)+' '+str(exc)) from exc
            y,stat,syst,cov,fits,shifts,factor = result
            _,a,b=label.split('_')
            title = ('TEST ONLY   ' if test else '')+'D⁰  '+tag.replace('_','–')+' GeV/c     (α, β) = ('+ALPHA[a]+', '+ALPHA[b]+')     '+m
            draw(pdf,title,result)
            for name,f in fits.items():
                tables['flat_tests'].append(dict(base,scenario=name,**f))
            for i,j in np.ndindex(3,3):
                tables['covariance'].append(dict(base,i=CENT[i],j=CENT[j],cov_stat=stat[i]**2 if i==j else 0.,
                    cov_syst=cov[i,j],rho_syst=correlation(cov)[i,j],cov_total=cov[i,j]+(stat[i]**2 if i==j else 0.),
                    group_scale_i=factor[i],group_scale_j=factor[j]))
            for name,ident,raw,used in shifts:
                row=dict(base,group_rule=name,source_group=ident[0],source_name=ident[1],variation=ident[2],code=ident[3])
                for i,suffix in enumerate(('0_10','10_40','40_80')):
                    row['raw_'+suffix]=raw[i]
                    row['used_'+suffix]=used[i]
                tables['signed_shifts'].append(row)
            if label in FOCUS or pairs:
                print(title)
                for name,f in fits.items():
                    print('  %-12s  p = %.4g   Z = %.2f' % (name,f['p_flat'],f['sigma_two_sided']))
    return tag


def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('run',type=Path,help='1–10 run folder containing Systematics/')
    p.add_argument('--five',type=Path,help='Optional custom 5–10 run folder')
    p.add_argument('--out',type=Path,help='Default: RUN/RadiusCentrality')
    p.add_argument('--mode',choices=MODES+['all'],help='Default: selected centroid in metadata.json')
    p.add_argument('--pairs',nargs='+',help='Example: radius_l11_l051 radius_l15_l051')
    args=p.parse_args()
    five=args.five or args.run.with_name(args.run.name+'_D0Pt_5_10')
    folders=[args.run/'Systematics/EffectiveRadius_1_10']
    if args.five or five.is_dir():
        folders.append(five/'Systematics/EffectiveRadius_5_10')
    else:
        print('5–10 sibling absent, processing 1–10 only.')
    out=args.out or args.run/'RadiusCentrality'
    out.mkdir(parents=True,exist_ok=True)
    tables=defaultdict(list)
    with PdfPages(out/'centrality.pdf') as pdf:
        for folder in folders:
            tag=run(folder,out,args.mode,args.pairs,pdf,tables)
            if folder.name!='EffectiveRadius_'+tag:
                raise ValueError('Wrong range in '+str(folder))
    for name,rows in tables.items():
        write(out/(name+'.tsv'),rows)
    print('Saved:',out)


if __name__=='__main__':
    main()
