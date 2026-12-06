#!/usr/bin/env bash
# Run from the project directory containing config.h. Requires Python >=3.6.
# Nominal sPlot outputs, weights and the range-specific cache must exist.
# Usage: bash Systematics/Binning/01_BinningJetPtNew.sh 1 10 [--dry-run]
#        bash Systematics/Binning/01_BinningJetPtNew.sh 5 10 [--nominal-only]
set -euo pipefail
python3 - "$@" <<'PY'
import argparse
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys

p = argparse.ArgumentParser(description='Jet-pT nominal + three reference styles with directional, width-limited reco shifts.')
p.add_argument('minimum', type=int, choices=[1, 5])
p.add_argument('maximum', type=int, choices=[10])
p.add_argument('--dry-run', action='store_true', help='Write plan and overrides without ROOT or input checks.')
p.add_argument('--nominal-only', action='store_true')
p.add_argument('--cache-prefix', default='./Output/CacheRM', help='Without _1_10.root / _5_10.root suffix.')
p.add_argument('--output', help='New output directory; defaults to Systematics/Binning/scanJetPtFinalV2_MIN_MAX.')
a = p.parse_args()
project = Path.cwd()
for name in ['config.h', 'config_hist.h', 'Unfolding/Machine.C']:
    if not (project/name).is_file():
        sys.exit('Run from project directory; missing '+name)
refs = [
    [1,2,3,4,5,6,7,8,9,10,13,16,25],
    [1,1.5,2,2.5,3,3.5,4.5,7,10,13,16,19,25],
    [1,1.5,2,2.5,3,4,5,7,9,11,13,18,25]]
truth = [1,2,3,4,5,7,9,11,13,15,20]
# The explicit 5 replaces 4.5 in the second reference for the 5--10 mode.
refs = [[a.minimum]+[x for x in r if x > a.minimum] for r in refs]
truth = [a.minimum]+[x for x in truth if x > a.minimum]
labels = ['ref_0_10', 'ref_10_40', 'ref_40_80']
plan = [('nominal', 0, refs)]
skipped = []
for label, r in zip(labels, refs):
    # shift is a direction, NOT a constant displacement in GeV/c.
    for shift in [0, -1, 1]:
        edges = list(r)
        for k in range(1, len(r)-1):
            requested = 0.5 if r[k] <= 5 else 1.0
            gap = r[k]-r[k-1] if shift < 0 else r[k+1]-r[k]
            edges[k] = r[k] + shift * min(requested, gap/2.0)
        if any(y <= x for x,y in zip(edges, edges[1:])):
            skipped.append((label, shift, 'non-increasing edges'))
            continue
        if len(edges) < len(truth):
            skipped.append((label, shift, 'Ntrue > Nreco'))
            continue
        plan.append((label, shift, [edges]*3))
scan = Path(a.output or 'Systematics/Binning/scanJetPtFinalV2_{}_{}'.format(a.minimum,a.maximum)).resolve()
scan.mkdir(parents=True, exist_ok=True)
# Refuse to mix a changed plan with older outputs. Use --output for a new scan.
manifest = dict(version=2, shift_rule="0.5 at edges <=5, 1 above5, capped at half original directional gap", d0_range=[a.minimum,a.maximum], cache_prefix=a.cache_prefix,
                truth=truth, plan=plan)
manifest_text = json.dumps(manifest, indent=2)+'\n'
mf = scan/'plan.json'
if mf.exists() and mf.read_text() != manifest_text:
    sys.exit('Existing scan has a different plan. Choose another --output directory.')
mf.write_text(manifest_text)
for name in ['overrides', 'runs', 'Output']:
    (scan/name).mkdir(exist_ok=True)

def fmt(edges):
    return ', '.join('{:g}'.format(x) for x in edges)

def override(recos):
    lines = ['{', '  UseCachedRM = true;', '  FillStandardRM = false;',
             '  FillCacheRM = false;', '  ClosureTest = false;', '  crossClosure = false;',
             '  CacheRMFileName = '+json.dumps(a.cache_prefix)+';',
             '  useCustomPtRecoBins = true;']
    for ic, edges in enumerate(recos):
        lines += ['  double reco%d[] = { %s };' % (ic,fmt(edges)),
                  '  ptRecoBinsVec[%d].assign(reco%d, reco%d + %d);' % (ic,ic,ic,len(edges))]
    lines += ['  double truth[] = { '+fmt(truth)+' };',
              '  for (int ic=0; ic<nCentralityBins; ++ic)',
              '    ptMcBinsVecCustom[ic].assign(truth, truth + %d);' % len(truth), '}']
    return '\n'.join(lines)+'\n'

with (scan/'planned_combinations.tsv').open('w') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['run_id','reference','shift_direction','reco_0_10','reco_10_40','reco_40_80','true_edges'])
    for i,(label,shift,recos) in enumerate(plan,1):
        rid = 'r{:06d}'.format(i)
        w.writerow([rid,label,shift]+[fmt(r) for r in recos]+[fmt(truth)])
        (scan/'overrides'/('override_'+rid+'.C')).write_text(override(recos))
with (scan/'skipped_combinations.tsv').open('w') as f:
    w = csv.writer(f,delimiter='\t'); w.writerow(['reference','shift_direction','reason']); w.writerows(skipped)
print('D0 range: {}--{}; nominal + {} variations'.format(a.minimum,a.maximum,len(plan)-1))
print('Plan: '+str(scan/'planned_combinations.tsv'))
print('Nominal override: '+str(scan/'overrides/override_r000001.C'))
for row in skipped:
    print('Skipped: {} direction={} ({})'.format(*row))
if a.dry_run:
    sys.exit(0)
root = shutil.which('root')
if not root:
    sys.exit('root is not in PATH')
cache = Path(a.cache_prefix+'_{}_{}.root'.format(a.minimum,a.maximum))
for file in [cache, project/'Output/Output_ICS2.root', project/'Output/Output_D02.root']:
    if not file.is_file():
        sys.exit('Missing required input: '+str(file))
# Check actual cache pT axes before starting any unfolding. Width limiting
# introduces quarter-GeV edges in 1--10; a half-GeV cache cannot represent them.
check_cache = scan/'check_cache_pt.C'
needed_reco = sorted(set(x for _,_,rs in plan for r in rs for x in r))
check_cache.write_text(
    '{ TFile *f=TFile::Open('+json.dumps(str(cache.resolve()))+');\n'
    'if (!f || f->IsZombie()) { gSystem->Exit(1); }\n'
    'double re[]={'+fmt(needed_reco)+'}; double tr[]={'+fmt(truth)+'};\n'
    'for (int c=0;c<3;++c) {\n'
    'TH2 *h=dynamic_cast<TH2*>(f->Get(Form("hCacheMatchPt_cent%d",c)));\n'
    'if (!h) { gSystem->Exit(1); }\n'
    'for (int a=0;a<2;++a) { TAxis *ax=a ? h->GetYaxis():h->GetXaxis();\n'
    'double *e=a ? tr:re; int n=a ? sizeof(tr)/sizeof(double):sizeof(re)/sizeof(double);\n'
    'for (int i=0;i<n;++i) { bool found=false;\n'
    'for (int b=1;b<=ax->GetNbins()+1;++b) '
    'if (TMath::Abs(ax->GetBinLowEdge(b)-e[i])<1e-8) found=true;\n'
    'if (!found) { cout << "Cache pT edge missing: " << e[i] << endl; '
    'gSystem->Exit(1); } } } } f->Close(); delete f; }\n')
with (scan/'check_cache_pt.log').open('w') as log:
    result = subprocess.run([root,'-l','-b','-q',str(check_cache)],stdout=log,stderr=subprocess.STDOUT)
if result.returncode:
    sys.exit('Cache pT binning is incompatible; see '+str(scan/'check_cache_pt.log')+
             '. Rebuild cache with matching edges (0.25 GeV/c reco grid covers both modes).')
# Deliberately no implicit resume: reusing an existing output after changing
# weights/config/cache would be unsafe. Completed runs require a fresh directory.
selected = plan[:1] if a.nominal_only else plan
for i in range(1,len(selected)+1):
    if (scan/'runs'/('r{:06d}'.format(i))/'done').exists():
        sys.exit('Completed run exists. Use a fresh --output directory to rerun.')
(project/'OutputPdf').mkdir(exist_ok=True)
for i,(label,shift,recos) in enumerate(selected,1):
    rid = 'r{:06d}'.format(i)
    run = scan/'runs'/rid
    run.mkdir(exist_ok=True)
    output = scan/'Output'/('OutputSpectra'+rid+'.root')
    if output.exists():
        sys.exit('Existing output; use a fresh --output directory: '+str(output))
    macro = str(project/'Unfolding/Machine.C')+('++' if i == 1 else '+')
    # InputFileIn=0 keeps the active config.h input rather than a stale filename.
    command = '{}(true,true,-30,4,0,{},{},{},{},{},0,0)'.format(
        macro,json.dumps(rid),a.minimum,a.maximum,
        json.dumps(str(scan/'overrides'/('override_'+rid+'.C'))),json.dumps(str(scan)))
    (run/'command.json').write_text(json.dumps([root,'-l','-b','-q',command],indent=2)+'\n')
    print('[{}] {} direction={}; log: {}'.format(rid,label,shift,run/'root.log'),flush=True)
    with (run/'root.log').open('w') as log:
        result = subprocess.run([root,'-l','-b','-q',command],stdout=log,stderr=subprocess.STDOUT)
    if result.returncode or not output.is_file() or output.stat().st_size == 0:
        sys.exit('ROOT failed or output missing: '+str(run/'root.log'))
    # Verify the output is readable and contains keys before marking success.
    check = run/'check.C'
    check.write_text('{ TFile *f=TFile::Open('+json.dumps(str(output))+'); '
        'if (!f || f->IsZombie() || f->TestBit(TFile::kRecovered) || f->GetNkeys()==0) '
        '{ gSystem->Exit(1); } f->Close(); delete f; }\n')
    with (run/'check.log').open('w') as log:
        result = subprocess.run([root,'-l','-b','-q',str(check)],stdout=log,stderr=subprocess.STDOUT)
    if result.returncode:
        sys.exit('Output validation failed: '+str(run/'check.log'))
    summary = scan/'summary.tsv'
    with summary.open('a') as f:
        w = csv.writer(f, delimiter='\t')
        if f.tell() == 0:
            w.writerow(['run_id','reco_pt_min','reco_pt_max','reco_n_bins',
                        'true_pt_min','true_pt_max','true_n_bins','min_width','max_width',
                        'step','trend','reco_edges','true_edges','override_file','root_log',
                        'reco_reference','shift_direction'])
        r = recos[0]
        widths = [y-x for x,y in zip(r,r[1:])]
        w.writerow([rid,r[0],r[-1],len(r)-1,truth[0],truth[-1],len(truth)-1,
                    min(widths),max(widths),0.25,label,fmt(r),fmt(truth),
                    str(scan/'overrides'/('override_'+rid+'.C')),str(run/'root.log'),label,shift])
    # For nominal, per-centrality edges are recorded in planned_combinations.tsv.
    (run/'done').write_text('ROOT returned success; output opened with keys.\n')
print('Done: '+str(scan/'Output'))
PY
