#!/usr/bin/env python3
"""Nominal ICS pipeline, run next to config.h. Python 3.6+, ROOT + RooUnfold.
python3 run_final.py --check-only
python3 run_final.py
python3 run_final.py --resume FinalRuns/<existing-run>
Binning: jet pT + z, five angularities, pTD, Nconst and lambda_0^1.
Supports D0 1--10 or 5--10; iterations 3/4/5 are exported from nominal; analytic prior scans use the nominal cache.
Jet reconstruction uses separate TTree responses; default inputs are TEST ONLY placeholders.
New runs are isolated; --resume uses the saved source/config snapshot.
ROOT macros and config are snapshotted; large inputs are linked, not copied.
"""
import argparse
import datetime
import hashlib
from fractions import Fraction
from math import gcd
import fcntl
import json
import os
from pathlib import Path
import re
import shutil
import signal
import shlex
import subprocess
import sys
import tempfile


D0_MIN = 1
RANGE_TAG = '1_10'
D0_ARGS = '1,10'
NO_PLOTS = False
EFFECTIVE_CENTROID = None


def set_range(minimum):
    global D0_MIN, RANGE_TAG, D0_ARGS
    if minimum not in (1, 5): raise RuntimeError('Supported D0 ranges: 1--10 and 5--10')
    D0_MIN = minimum
    RANGE_TAG = str(minimum)+'_10'
    D0_ARGS = str(minimum)+',10'


BINNING_SCRIPTS = ['Systematics/Binning/01_BinningJetPtNew.sh',
                   'Systematics/Binning/02_BinningObservables.sh']
BINNING_OBSERVABLES = [('z','Z'), ('l11','L11'), ('l11p5','L11p5'),
                       ('l12','L12'), ('l13','L13'), ('l10p5','L10p5'),
                       ('ptd','PTD'), ('nconst','Nconst'), ('l10','L10')]

def paper_systematics_input(cfg):
    body = function_body(uncomment(cfg), 'LoadPaperD0Systematics')
    match = re.search(r'fileName\s*=\s*"([^"]+\.root)"', body)
    if not match or Path(match.group(1)).name != 'D0_y1p0_results_sources.root':
        raise RuntimeError('Update LoadPaperD0Systematics in config.h to the new '
                           'D0_y1p0_results_sources.root loader. With --resume, '
                           'the saved workspace config.h is used; start a new run '
                           'to use your updated project configuration.')
    return match.group(1)


def paper_systematics_keys():
    sources = ['TPCTracking', 'PID', 'SignalExtraction', 'DaughterPtCut',
               'TopologicalCut', 'DoubleCount', 'VertexSys', 'Secondary',
               'Luminosity', 'total']
    return ['Systematics/gSys_'+s+'_'+c for s in sources
            for c in ['0_10','10_20','20_40','40_60','60_80']]


def uncomment(text):
    # Preserve strings (including // inside URLs), remove C++ comments.
    return re.sub(r'"(?:\\.|[^"\\])*"|/\*[\s\S]*?\*/|//[^\n]*',
                  lambda m: m.group() if m.group().startswith('"') else ' ', text)


def function_body(text, name):
    m = re.search(r'\b' + name + r'\s*\([^;]*?\)\s*\{', text)
    if not m:
        raise RuntimeError('Cannot locate function ' + name)
    start = m.end(); depth = 1
    for i in range(start, len(text)):
        if text[i] == '{': depth += 1
        if text[i] == '}': depth -= 1
        if depth == 0: return text[m.start():i+1]
    raise RuntimeError('Unclosed function ' + name)


def literal(text, name):
    m = re.search(r'\bTString\s+' + name + r'\s*=\s*("(?:\\.|[^"\\])*")\s*;', text)
    if not m:
        raise RuntimeError(name + ': expected one literal TString path in config.h')
    return json.loads(m.group(1))


def root_check(root, work, files, name):
    # files: (path, required keys). A separate ROOT process verifies readable files.
    code = ['#include "TFile.h"', '#include "TSystem.h"', '#include <iostream>',
            'void '+name+'() {']
    for path, keys in files:
        code += ['{ TFile *f=TFile::Open('+json.dumps(str(path))+',"READ");',
                 'if(!f || f->IsZombie() || f->TestBit(TFile::kRecovered)) { gSystem->Exit(2); return; }',
                 'if(f->GetNkeys()==0) { gSystem->Exit(3); return; }']
        for key in keys:
            code += ['if(!f->Get('+json.dumps(key)+')) { std::cerr << "Missing key: " << '+json.dumps(key)+' << std::endl; gSystem->Exit(4); return; }']
        code += ['f->Close(); delete f; }']
    code += ['std::cout << "PIPELINE_CHECK_OK" << std::endl; gSystem->Exit(0); }']
    (work/(name+'.C')).write_text('\n'.join(code)+'\n')
    run(root, work, name, name+'.C')
    if 'PIPELINE_CHECK_OK' not in (work/'logs'/(name+'.log')).read_text(errors='replace'):
        raise RuntimeError(name+': ROOT check did not finish (possible interpreter error)')


def run(root, work, stage, expression):
    log = work/'logs'/(stage+'.log')
    print('[{}] {}\n  log: {}'.format(stage, expression, log), flush=True)
    cmd = expression if isinstance(expression, list) else [root, '-l', '-b', '-q', expression]
    (work/'logs'/(stage+'_command.json')).write_text(json.dumps(cmd, indent=2))
    with log.open('w') as out:
        process = subprocess.Popen(cmd, cwd=str(work), stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, universal_newlines=True,
                                   errors='replace', bufsize=1)
        # ROOT progress uses carriage returns. Keep diagnostics, omit only progress text.
        for line in process.stdout:
            clean = re.sub(r'Training:\s*', '', line)
            clean = re.sub(r'^\s*\(\d+(?:\.\d+)?%\)', '', clean)
            if clean.strip():
                out.write(clean if clean.endswith('\n') else clean+'\n')
                out.flush()
        code = process.wait()
    result = {'returncode':code}
    if code < 0:
        try: result['signal'] = signal.Signals(-code).name
        except ValueError: result['signal'] = str(-code)
    (work/'logs'/(stage+'_exit.json')).write_text(json.dumps(result,indent=2))
    if code:
        print('\n'.join(log.read_text(errors='replace').splitlines()[-35:]))
        reason = 'return code '+str(code)
        if 'signal' in result: reason += ' ('+result['signal']+')'
        raise RuntimeError(stage+' failed: '+reason+'; see '+str(log))


# Codes are shared by both generated entry points.
JETS_RECO_VARIANTS = [
    (21, 'trackEffMinus', '_jetRecEfficiencyMinus'),
    (22, 'trackEffPlus', '_jetRecEfficiencyPlus'),
    (23, 'nHitsFitMinus', '_jetnHitsFit13'),
    (24, 'nHitsFitPlus', '_jetnHitsFit17'),
    (25, 'kTDrop', '_jetKTDrop'),
    (26, 'DcaMinus', '_jetDCAMinus'),
    (27, 'DcaPlus', '_jetDCAPlus'),
    (28, 'hadrCorr', '_jetHadronicCorr'),
]


def replace_jet_switch(code, records):
    pattern = r'if\s*\(\s*_systematicSPlot\s*==\s*(2[1-8])\s*\)\s*\{[^{}]*\}'
    matches = list(re.finditer(pattern, code))
    if [int(m.group(1)) for m in matches] not in [list(range(21,28)), list(range(21,29))]:
        raise RuntimeError('Unexpected jet-reconstruction switch; expected contiguous codes 21..27 or 21..28')
    between = code[matches[0].start():matches[-1].end()]
    if re.sub(pattern, '', uncomment(between)).strip():
        raise RuntimeError('Unexpected code between jet-reconstruction cases')
    block = []
    for row in records:
        block.append('if (_systematicSPlot == %d) {\n'
                     '    sys = %s;\n    RealJetsFileData = %s;\n'
                     '    InputFile = RealJetsFileData;\n    McJetsFileData = %s;\n}' %
                     (row['code'], json.dumps(row['suffix']), json.dumps(row['data']), json.dumps(row['mc'])))
    code = code[:matches[0].start()]+'\n'.join(block)+code[matches[-1].end():]
    return re.sub(r'(_systematicSPlot\s*<=\s*)27\b', r'\g<1>28', code)


def prepare_jets_reco(work, manifest):
    folder = ('Systematics/JetsReco/scanJetsReco_' + RANGE_TAG)
    make_dir(work/folder/'Output')
    inputs_path = work/'Systematics/JetsReco/pipeline_inputs.json'
    cfg = uncomment((work/'config.h').read_text())
    nominal_data = literal(cfg, 'RealJetsFileData')
    nominal_mc = literal(cfg, 'McJetsFileData')
    if not inputs_path.exists():
        inputs_path.write_text(json.dumps({
            'test_only': True,
            'note': 'PLACEHOLDERS: identical nominal files in every variation. Edit data/mc paths here for final inputs.',
            'variations': [{'code':code, 'label':label, 'data':nominal_data, 'mc':nominal_mc}
                           for code,label,_ in JETS_RECO_VARIANTS]
        }, indent=2)+'\n')
    spec = json.loads(inputs_path.read_text())
    if not isinstance(spec.get('test_only'), bool):
        raise RuntimeError('Jet reconstruction inputs require boolean test_only')
    variations = spec['variations']
    if [(r['code'],r['label']) for r in variations] != [(c,l) for c,l,_ in JETS_RECO_VARIANTS]:
        raise RuntimeError('Unexpected jet reconstruction code/label mapping in '+str(inputs_path))
    records = [{'code':0,'label':'nominal','suffix':'','data':nominal_data,'mc':nominal_mc}]
    for row,(_,_,suffix) in zip(variations,JETS_RECO_VARIANTS):
        records.append(dict(row,suffix=suffix))
    for row in records:
        for key in ('data','mc'):
            path=Path(row[key])
            if not path.is_absolute(): path=Path(manifest['project'])/path
            path=path.resolve()
            if not path.is_file() or path.stat().st_size==0:
                raise RuntimeError('Missing jet reconstruction '+key+': '+str(path))
            row[key]=str(path)
    if not spec['test_only'] and all((r['data'],r['mc'])==(records[0]['data'],records[0]['mc']) for r in records[1:]):
        raise RuntimeError('All jet reconstruction inputs are nominal: keep test_only=true')
    print('JET RECONSTRUCTION: '+('TEST ONLY — identical-input placeholders allowed' if spec['test_only'] else 'configured variation inputs'),flush=True)
    for source,target,entry,newentry in [
        ('sPlot/Simple_splot.C','sPlot/Simple_splotJetsReco.C','Simple_splot','Simple_splotJetsReco'),
        ('Unfolding/Machine.C','Unfolding/MachineJetsReco.C','Machine','MachineJetsReco')]:
        code=replace_jet_switch((work/source).read_text(),records)
        code,n=re.subn(r'void\s+'+entry+r'\s*\(', 'void '+newentry+'(',code)
        if n!=1: raise RuntimeError('Cannot find '+entry+' entry point')
        code=code.replace('"../config.h"','"../config_prior.h"')
        code=code.replace('"../config_hist.h"','"../config_hist_prior.h"')
        # Dedicated macro only: do not overwrite the shared diagnostic response.
        code=re.sub(r'TFile\s*\*outFile = new TFile\("Tests/rurResponse2D.root", "RECREATE"\);\s*'
                    r'for \(int c = 0; c < 3; c\+\+\) \{\s*rurResponse2D\[c\]\[0\].Write\(\);\s*\}\s*outFile->Close\(\);',
                    '// Shared response diagnostic omitted in the pipeline jet scan.',code)
        (work/target).write_text(code)
    override='Systematics/JetsReco/pipeline_jets_reco.C'
    (work/override).write_text('''{
  UseCachedRM = false;
  FillStandardRM = true;
  FillCacheRM = false;
  ClosureTest = false;
  crossClosure = false;
  useGRefWeight = true;
  SavePdfCanvases = false;
}
''')
    keys=[]
    for a in range(9):
        for c in range(3):
            name='Lambda%d_%d_it3_ICS'%(a,c)
            keys += [name,'CovStat_'+name,'RCP_5_20_'+name]
    stages=[]; summary=['run_id\tsystematicSPlot\tjets_reco_label\tmc_file\tdata_file\troot_file\ttest_only']
    headers=['config_prior.h','config_hist_prior.h',override]
    for i,row in enumerate(records,1):
        code,label,suffix=row['code'],row['label'],row['suffix']
        splot_files=[('Output/Output_ICS'+suffix+'2.root',[]),('Output/Output_D0'+suffix+'2.root',[])]
        if code:
            macro='sPlot/Simple_splotJetsReco.C'
            command=macro+('+(0,"Output","Output2"' + (','+D0_ARGS+','))+str(code)+')'
            stages.append(('jetsreco_splot_'+label,'23_jetsreco_splot_'+label,macro,command,splot_files,[row['data'],row['mc']]))
        macro='Unfolding/MachineJetsReco.C'
        runid='r%06d'%i
        output=folder+'/Output/OutputSpectra'+runid+'.root'
        command=macro+'+(true,true,-30,4,0,"'+runid+('"' + (','+D0_ARGS+',') + '"')+override+'","'+folder+'",0,'+str(code)+')'
        stages.append(('jetsreco_'+label,'23_jetsreco_'+label,macro,command,[(output,keys)],
                       [row['data'],row['mc'],('RhoInvest/output/RhoInvest_ICS_D0_' + RANGE_TAG + '_gRefFit2.root')]+[p for p,_ in splot_files]))
        summary.append('%s\t%d\t%s\t%s\t%s\t%s\t%s'%(runid,code,label,row['mc'],row['data'],output,spec['test_only']))
    (work/folder/'summary.tsv').write_text('\n'.join(summary)+'\n')
    (work/folder/'README.txt').write_text(
        'TEST ONLY\n' if spec['test_only'] else 'Configured jet-reconstruction variation inputs\n')
    with (work/folder/'README.txt').open('a') as f:
        f.write('r000001: nominal TTree response control. r000002..r000009: codes 21..28.\n'
                'Both sPlot and Machine use the same generated input mapping. No nominal response cache reuse.\n'
                'Nominal gRefMult weights are held fixed. No Barlow test or systematic combination here.\n'
                'For final samples edit ../pipeline_inputs.json; set test_only=false only after replacing placeholders.\n'
                'DCA minus/plus mean track DCA 0.8/1.2 cm (nominal 1 cm), not hadronic-correction DCA_z.\n')
    return stages,headers


def prepare_systematics_combination(work,manifest,root,previous_stages):
    source=Path(manifest['project'])/'Systematics/run_final_systematics.py'
    target=work/'Systematics/run_final_systematics.py'
    if not source.is_file():
        raise RuntimeError('Install the companion Systematics/run_final_systematics.py in the main project')
    if source.resolve()!=target.resolve(): shutil.copy2(str(source),str(target))
    import importlib.util
    spec=importlib.util.spec_from_file_location('pipeline_systematics_adapter',str(target))
    adapter=importlib.util.module_from_spec(spec); spec.loader.exec_module(adapter)
    out=work/('Systematics/Combined_' + RANGE_TAG)
    tools=adapter.snapshot_tools(Path(manifest['project']),out)
    test=json.loads((work/'Systematics/JetsReco/pipeline_inputs.json').read_text())['test_only']
    suffix='_TEST_ONLY' if test else ''
    result=('Systematics/Combined_' + RANGE_TAG + '/final_systematics')+suffix+('_' + RANGE_TAG + '.root')
    dependencies=sorted(set(path for st in previous_stages for path,_ in st[4]))
    dependencies += ['Systematics/JetsReco/pipeline_inputs.json']
    macro='Systematics/run_final_systematics.py'
    stage=('combine','24_combine_systematics',macro,
           [sys.executable,macro,'--run',str(work),'--root',root],
           [(result,['PipelineStatus','NominalUnfolding','nconst','l10'])],dependencies)
    return stage, [str(p.relative_to(work)) for p in tools.values()]




def prepare_effective_radii(work, manifest, combine_stage, previous_stages):
    relative = 'Systematics/run_effective_radii.py'
    config = 'Systematics/effective_radii_config.json'
    for name in (relative, config):
        source = Path(manifest['project'])/name
        target = work/name
        if name == config and target.is_file(): continue
        if not source.is_file(): raise RuntimeError('Missing effective-radius file: '+str(source))
        if source.resolve() != target.resolve(): shutil.copy2(str(source), str(target))
    output = 'Systematics/EffectiveRadius_' + RANGE_TAG
    combined = 'Systematics/Combined_' + RANGE_TAG
    command = [sys.executable, relative, '--run', str(work), '--config', config]
    if EFFECTIVE_CENTROID: command += ['--centroid', EFFECTIVE_CENTROID]
    dependencies = sorted(set(path for st in previous_stages for path,_ in st[4]))
    dependencies += [config, combined+'/components_config.json',
                     combined+'/control_references.json', combined+'/combiner_config.json',
                     combined+'/run_info.json', combined+'/tools/index.json']
    return ('effective_radii','25_effective_radii',relative,command,
            [(output+'/effective_radii.root',['metadata','mc_rho','center','linear','exponential']),
             (output+'/COMPLETE.json',[])], dependencies)


def prepare_final_plots(work, manifest, combine_stage):
    relative = 'Systematics/run_final_plots.py'
    plotter = 'Systematics/finalPlot_from_systematics_root_v17_lido_spectra.py'
    # Refresh the small runner, but retain the run's plotting settings on resume.
    for name in (relative, plotter):
        source = Path(manifest['project'])/name
        target = work/name
        if name == plotter and target.is_file(): continue
        if not source.is_file(): raise RuntimeError('Missing plotting script: '+str(source))
        if source.resolve() != target.resolve(): shutil.copy2(str(source), str(target))
    result = combine_stage[4][0][0]
    output = ('Systematics/Combined_' + RANGE_TAG + '/FinalPlots')
    test = json.loads((work/'Systematics/JetsReco/pipeline_inputs.json').read_text())['test_only']
    command = [sys.executable, relative, '--root-file', result, '--d0-min', str(D0_MIN), '--plotter', plotter,
               '--output-dir', output]
    if test: command.append('--test-only')
    outputs = [(output+('/D0Pt_' + RANGE_TAG + '/')+name+'_v9.pdf', []) for name in
               ('results','results_by_centrality','results_RCP','results_RCP_overlay','results_spectra_RCP_panel')]
    return ('plots','25_final_plots',relative,command,outputs,[result,plotter])


def check_stage_outputs(root, work, outputs, short):
    if short == 'effective_radii':
        root_check(root, work, [outputs[0]], 'check_effective_radii')
        marker = work/outputs[1][0]
        record = json.loads(marker.read_text())
        for name, stats in record['outputs'].items():
            path = marker.parent/name
            if not path.is_file() or [path.stat().st_size,path.stat().st_mtime_ns] != stats:
                raise RuntimeError('Changed effective-radius output: '+str(path))
        return
    if short != 'plots':
        return root_check(root, work, outputs, 'check_'+short)
    for name, _ in outputs:
        path = work/name
        if not path.is_file() or path.stat().st_size < 100:
            raise RuntimeError('Missing/empty plot: '+str(path))
        with path.open('rb') as f:
            if f.read(5) != b'%PDF-': raise RuntimeError('Invalid PDF: '+str(path))


def configure_five_ten(code):
    """Change only literal jet-pT arrays in the new 5--10 config snapshot."""
    import ast
    for name in ('ptRecoBinsVec', 'ptMcBinsVecCustom'):
        clean = re.sub(r'"(?:\\.|[^"\\])*"|/\*[\s\S]*?\*/|//[^\n]*',
                       lambda m: m.group() if m.group().startswith('"') else ' '*len(m.group()), code)
        matches = list(re.finditer(r'\b'+name+r'\s*\[[^]]+\]\s*=\s*\{', clean))
        if len(matches) != 1: raise RuntimeError('Expected one initializer: '+name)
        start = matches[0].end()-1
        depth = 0
        for end in range(start,len(clean)):
            if clean[end]=='{': depth+=1
            elif clean[end]=='}':
                depth-=1
                if depth==0: break
        value = clean[start:end+1]
        if not re.fullmatch(r'[\s{},+\-\d.eE]+',value):
            raise RuntimeError('Expected literal jet binning: '+name)
        rows = ast.literal_eval(value.replace('{','[').replace('}',']'))
        if len(rows)!=3: raise RuntimeError('Expected three centralities: '+name)
        rows = [[5]+[x for x in row if x>5] for row in rows]
        if any(len(row)<2 or any(b<=a for a,b in zip(row,row[1:])) for row in rows):
            raise RuntimeError('Invalid 5--10 jet binning: '+name)
        replacement = '{\n'+',\n'.join('    {'+', '.join('%g'%x for x in row)+'}' for row in rows)+'\n}'
        code = code[:start]+replacement+code[end+1:]
    code,n = re.subn(r'(?m)^(\s*bool\s+useCustomPtRecoBins\s*=)[^;]*;',r'\1 true;',code)
    if n!=1: raise RuntimeError('Expected useCustomPtRecoBins declaration')
    return code


def combined_result(work):
    selected=json.loads((work/'manifest.json').read_text())['D0_range']
    tag=str(selected[0])+'_10'
    test=json.loads((work/'Systematics/JetsReco/pipeline_inputs.json').read_text())['test_only']
    path=work/('Systematics/Combined_'+tag)/('final_systematics'+('_TEST_ONLY' if test else '')+'_'+tag+'.root')
    if not path.is_file(): raise RuntimeError('Missing combined result: '+str(path))
    return path,test


def run_both(args):
    """Sequential runs with separate caches/state; never clone physics outputs."""
    one=args.resume.resolve()
    manifest=json.loads((one/'manifest.json').read_text())
    if manifest.get('D0_range')!=[1,10]: raise RuntimeError('--both --resume must point to the 1--10 run')
    project=Path(manifest['project']).resolve()
    runner=Path(__file__).resolve()
    pairfile=one/'paired_run.json'
    with (one/'.paired.lock').open('a') as lock:
        try: fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError: raise RuntimeError('Paired pipeline already running')
        if pairfile.exists():
            pair=json.loads(pairfile.read_text())
            five=Path(pair['five_ten'])
        else:
            five=one.with_name(one.name+'_D0Pt_5_10')
            if five.exists(): raise RuntimeError('Target already exists: '+str(five))
            pair={'one_ten':str(one),'five_ten':str(five)}
            pairfile.write_text(json.dumps(pair,indent=2)+'\n')
        common=[sys.executable,str(runner),'--root',args.root,'--no-plots']
        if args.centroid: common += ['--centroid',args.centroid]
        prior=[]
        if args.prior_config: prior=['--prior-config',str(args.prior_config.resolve())]
        subprocess.run(common+['--resume',str(one)]+prior,check=True,cwd=str(project))
        if (five/'manifest.json').is_file():
            if json.loads((five/'manifest.json').read_text())['D0_range']!=[5,10]:
                raise RuntimeError('Wrong range in paired run')
            command=common+['--resume',str(five)]+prior
        else:
            if five.exists():
                raise RuntimeError('Incomplete 5--10 initialization (no manifest): '+str(five)+'. Rename that directory before retrying.')
            command=common+['--d0-min','5','--work-dir',str(five),
                            '--jets-inputs',str(one/'Systematics/JetsReco/pipeline_inputs.json')]+prior
        command += ['--splot-source',str(one)]
        subprocess.run(command,check=True,cwd=str(project))
        first,test1=combined_result(one); second,test2=combined_result(five)
        output=one/'FinalPlotsBoth'
        make_dir(output)
        source=project/'Systematics/run_final_plots.py'
        plotter=one/'Systematics/finalPlot_from_systematics_root_v17_lido_spectra.py'
        if not plotter.is_file(): shutil.copy2(str(project/'Systematics'/plotter.name),str(plotter))
        target=output/'run_final_plots.py'
        shutil.copy2(str(source),str(target))
        command=[sys.executable,str(target),'--root-file',str(first),'--root-file-5-10',str(second),
                 '--plotter',str(plotter),'--output-dir',str(output)]
        for name in ('run_paired_reports.py', 'plot_systematics_combiner_diagnostics_v9.py'):
            shutil.copy2(str(project/'Systematics'/name), str(output/name))
        command += ['--run-1-10', str(one), '--run-5-10', str(five)]
        if test1 or test2: command.append('--test-only')
        run(args.root,one,'26_final_plots_both',command)
        (output/'inputs.json').write_text(json.dumps(dict(pair,root_1_10=str(first),root_5_10=str(second),
                                                       test_only=test1 or test2),indent=2)+'\n')
        print('BOTH RANGES COMPLETE: '+str(output))


def import_shared_splots(root, work, manifest):
    source = manifest.get('splot_source')
    if not source: return []
    source = Path(source).resolve()
    donor = json.loads((source/'manifest.json').read_text())
    if manifest['D0_range'] != [5,10] or donor['D0_range'] != [1,10] or source == work:
        raise RuntimeError('sPlot sharing requires a separate 1--10 source and 5--10 destination')
    for key in ('RealJetsFileData','McJetsFileData'):
        if literal(uncomment((source/'config.h').read_text()),key) != literal(uncomment((work/'config.h').read_text()),key):
            raise RuntimeError('Shared sPlot input mismatch: '+key)
    mapping='Systematics/JetsReco/pipeline_inputs.json'
    if json.loads((source/mapping).read_text()) != json.loads((work/mapping).read_text()):
        raise RuntimeError('Shared sPlot jet variation mappings differ')
    state=json.loads((source/'pipeline_state.json').read_text())
    required=['splot','d0meson','sweight']+['jetsreco_splot_'+label for _,label,_ in JETS_RECO_VARIANTS]
    for stage in required:
        record=state.get(stage,{})
        if not record.get('outputs'): raise RuntimeError('Source sPlot stage not complete: '+stage)
        for name,stats in record['outputs'].items():
            path=source/name
            if not path.is_file() or [path.stat().st_size,path.stat().st_mtime_ns]!=stats:
                raise RuntimeError('Source stage output changed: '+str(path))
    suffixes=['','_ChebysevBkg','_DoubleGaussSgn','_StudentTSignal','_NarrowFit','_WideFit','_KeepNegative']
    for label in ('TPCTrack','PID','SingleTrackPt','TopoEff','DoubleCounting','VertexCorr','SecondaryTrack'):
        suffixes += ['_paper'+label+'Up','_paper'+label+'Down']
    suffixes += [suffix for _,_,suffix in JETS_RECO_VARIANTS]
    paths=['Output/Output_'+kind+suffix+'2.root' for suffix in suffixes for kind in ('ICS','D0')]
    # Check every source before replacing any local file. Copies protect the source run.
    root_check(root,work,[(str(source/name),[]) for name in paths],'check_shared_splot_source')
    copied=0
    for name in paths:
        src=source/name; dst=work/name
        if dst.is_file() and not dst.is_symlink() and (src.stat().st_size,src.stat().st_mtime_ns)==(dst.stat().st_size,dst.stat().st_mtime_ns): continue
        make_dir(dst.parent)
        if dst.exists() or dst.is_symlink():
            dst.rename(dst.with_name(dst.name+'.before_shared_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f')))
        shutil.copy2(str(src),str(dst)); copied+=1
    print('[shared sPlot] Verified %d files; copied %d from %s'%(len(paths),copied,source),flush=True)
    return paths


def check_python_dependencies():
    import importlib
    failures = []
    for module in ('numpy', 'pandas', 'matplotlib', 'scipy', 'uproot'):
        try:
            importlib.import_module(module)
        except Exception as exc:
            failures.append(module + ': ' + str(exc))
    if failures:
        raise RuntimeError('Python dependencies unavailable in ' + sys.executable + '\n' + '\n'.join(failures))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--d0-min', type=int, choices=[1,5], default=None, help='New run D0 lower bound; resume reads manifest')
    ap.add_argument('--splot-source', type=Path, help='Reuse all sPlot variants from a completed 1--10 run')
    ap.add_argument('--jets-inputs', type=Path, help='Initial jet variation mapping for a new run')
    ap.add_argument('--no-plots', action='store_true', help='Stop after systematics combination')
    ap.add_argument('--both', action='store_true', help='Finish resumed 1--10, run separate 5--10, then plot both')
    ap.add_argument('--work-dir', type=Path, help=argparse.SUPPRESS)
    ap.add_argument('--check-only', action='store_true', help='Check input paths and ROOT readability only')
    ap.add_argument('--root', default='root', help='ROOT executable')
    ap.add_argument('--resume', type=Path, help='Continue an existing run using its saved sources/config')
    ap.add_argument('--from', dest='start', choices=['splot','grefmult','cache','nominal','d0meson','sweight',
                             'binning_jetpt','binning_observables','iterations','prior','prior_nominal',
                             'prior_pt_plus','prior_pt_minus','prior_second_plus','prior_second_minus','jetsreco','combine','effective_radii','plots']+
                            ['jetsreco_'+label for label in ['nominal']+[v[1] for v in JETS_RECO_VARIANTS]]+
                            ['binning_'+name for name,_ in BINNING_OBSERVABLES],
                    help='With --resume, rerun this stage and all following stages')
    ap.add_argument('--prior-config', type=Path, help='Import ONLY the analytic prior block; keep saved nominal config unchanged')
    ap.add_argument('--centroid', choices=['center','linear','exponential'], help='Effective-radius estimator only; all three are also saved for comparison')
    args = ap.parse_args()
    check_python_dependencies()
    global NO_PLOTS, EFFECTIVE_CENTROID
    NO_PLOTS = args.no_plots
    EFFECTIVE_CENTROID = args.centroid
    if args.both:
        if not args.resume: ap.error('--both currently requires --resume of the 1--10 run')
        if args.start or args.check_only or args.no_plots or args.d0_min or args.work_dir or args.jets_inputs or args.splot_source:
            ap.error('--both accepts --resume, --root and --prior-config only')
        run_both(args)
        return
    if args.resume:
        selected = json.loads((args.resume/'manifest.json').read_text())['D0_range']
        if selected not in ([1,10],[5,10]): raise RuntimeError('Unsupported saved D0 range')
        if args.d0_min is not None and args.d0_min != selected[0]:
            ap.error('--d0-min disagrees with saved run; create a new run instead')
        set_range(selected[0])
    else:
        set_range(args.d0_min or 1)
    if args.start == 'jetsreco': args.start = 'jetsreco_nominal'
    if args.start == 'prior': args.start = 'prior_nominal'
    if args.start == 'binning_observables': args.start = 'binning_z'
    if args.start and not args.resume: ap.error('--from requires --resume')
    if args.resume:
        if args.jets_inputs: ap.error('Edit the saved pipeline_inputs.json when resuming')
        root = shutil.which(args.root)
        if not root: raise RuntimeError('ROOT not in PATH: '+args.root)
        work = args.resume.resolve()
        if args.splot_source:
            mf=work/'manifest.json'
            meta=json.loads(mf.read_text()); meta['splot_source']=str(args.splot_source.resolve())
            mf.write_text(json.dumps(meta,indent=2))
        pipeline(root, work, args.check_only, args.start, args.prior_config)
        return
    project = Path.cwd().resolve()
    sources = ['config.h', 'config_hist.h', 'sPlot/Simple_splot.C',
               'RhoInvest/RhoInvest.C', 'Unfolding/Machine.C'] + BINNING_SCRIPTS
    for p in sources:
        if not (project/p).is_file(): raise RuntimeError('Run next to config.h; missing '+p)
    root = shutil.which(args.root)
    if not root: raise RuntimeError('ROOT not in PATH: '+args.root)
    cfg_raw = (project/'config.h').read_text()
    cfg = uncomment(cfg_raw)
    machine = uncomment((project/'Unfolding/Machine.C').read_text())
    # Nominal ICS; each D0 range has an isolated workspace.
    names = ['RealJetsFileData', 'McJetsFileData', 'DoubleCounting',
             'NeilFONLL', 'D0SpectraBeforeShift', 'PaperD0Spectrum']
    named = {n: literal(cfg, n) for n in names}
    if literal(cfg, 'Method') != 'ICS' or literal(cfg, 'outRoot') != 'Output':
        raise RuntimeError('This version requires Method="ICS" and outRoot="Output"')
    inputs = list(named.values()) + [paper_systematics_input(cfg_raw)]
    for text, funcs in [(cfg, ['LoadEfficiency1DCut', 'LoadPriorShapeWeights']),
                        (machine, ['LoadDataFactors'])]:
        for func in funcs:
            body = function_body(text, func)
            inputs.extend(re.findall(r'"([^"\n]+\.root)"', body))
    # Ignore bare filenames in diagnostic messages; retain path literals.
    inputs = sorted(set(p for p in inputs if '/' in p or p in named.values()))
    resolved = {}
    missing = []
    for p in inputs:
        path = Path(os.path.expandvars(os.path.expanduser(p)))
        if not path.is_absolute(): path = project/path
        path = path.resolve()
        if not path.is_file() or path.stat().st_size == 0 or not os.access(str(path), os.R_OK):
            missing.append(str(path))
        else: resolved[p] = str(path)
    if missing: raise RuntimeError('Missing/unreadable inputs:\n  '+'\n  '.join(missing))
    print('Inputs from config.h and active nominal loaders:')
    for p in resolved.values(): print('  '+p)
    if args.work_dir:
        work = args.work_dir.resolve()
        work.mkdir(parents=True, exist_ok=False)
    else:
        work = Path(tempfile.mkdtemp(prefix=datetime.datetime.now().strftime('%Y%m%d_%H%M%S_'),
                                    dir=str(make_dir(project/'FinalRuns'))))
    make_dir(work/'logs')
    # Source snapshot with preserved relative include layout; omit compiled products.
    for folder in ['sPlot', 'Unfolding', 'RhoInvest']:
        for src in (project/folder).rglob('*'):
            if src.is_file() and src.suffix in ('.C', '.h', '.hpp', '.cxx'):
                dst = work/src.relative_to(project); make_dir(dst.parent); shutil.copy2(str(src), str(dst))
    for src in project.iterdir():
        if src.is_file() and (src.suffix in ('.h', '.C') or src.name=='.rootrc'):
            shutil.copy2(str(src), str(work/src.name))
    for relative in BINNING_SCRIPTS:
        saved = work/Path(relative).with_suffix('.source.sh')
        make_dir(saved.parent)
        shutil.copy2(str(project/relative), str(saved))
    # Runtime RooUnfold installations may be project-local.
    for src in project.iterdir():
        if src.is_dir() and src.name.lower().startswith('roounfold'):
            (work/src.name).symlink_to(src, target_is_directory=True)
    # Use absolute input filenames in the COPY only; original config.h is untouched.
    copy_cfg = cfg_raw
    for p, absolute in resolved.items():
        copy_cfg = copy_cfg.replace('"'+p+'"', json.dumps(absolute))
    # Override nominal controls in the snapshot before compiling any macro.
    overrides = {'ClosureTest':'false', 'crossClosure':'false', 'UseCachedRM':'false',
                 'FillStandardRM':'true', 'FillCacheRM':'false', 'useGRefWeight':'true'}
    for key, value in overrides.items():
        pattern = r'(?m)^(\s*bool\s+'+key+r'\s*=)[^;]*;'
        copy_cfg, count = re.subn(pattern, lambda m: m.group(1)+' '+value+';', copy_cfg)
        if count != 1: raise RuntimeError('Expected one declaration of '+key)
    if D0_MIN == 5: copy_cfg = configure_five_ten(copy_cfg)
    (work/'config.h').write_text(copy_cfg)
    for directory in ['Output', 'OutputPdf', 'RhoInvest/output', 'Results', 'Tests']:
        make_dir(work/directory)
    if (project/'Data').is_dir(): (work/'Data').symlink_to(project/'Data', target_is_directory=True)
    # Machine's FONLL input paths are hard-coded under Output/.
    for p, absolute in resolved.items():
        if p.startswith(('Output/', './Output/')):
            dest = work/p; make_dir(dest.parent); dest.symlink_to(absolute)
    if args.jets_inputs:
        destination=work/'Systematics/JetsReco/pipeline_inputs.json'
        make_dir(destination.parent)
        shutil.copy2(str(args.jets_inputs.resolve()),str(destination))
    manifest = {'project':str(project), 'D0_range':[D0_MIN,10], 'inputs':resolved,
                'overrides':overrides, 'cache':'separate cache-only pass; all subsequent unfolding uses cache',
                'sources_sha256':{p:hashlib.sha256((project/p).read_bytes()).hexdigest() for p in sources}}
    if args.splot_source: manifest['splot_source']=str(args.splot_source.resolve())
    (work/'manifest.json').write_text(json.dumps(manifest, indent=2))
    pipeline(root, work, args.check_only, args.start, args.prior_config)


def signature(work, manifest, macro, dependencies):
    files = [work/'config.h', work/'config_hist.h', work/macro]
    files += list(work.glob('*.C'))
    # Generated validation macros are not physics inputs.
    files = [p for p in files if not p.name.startswith('check_') and p.name not in ('pipeline_cache.C', 'pipeline_nominal.C')]
    hashes = {str(p.relative_to(work)): hashlib.sha256(p.read_bytes()).hexdigest()
              for p in files if p.is_file()}
    stats = {}
    for p in list(manifest['inputs'].values()) + [str(work/d) for d in dependencies]:
        f = Path(p); st = f.stat()
        stats[str(f.resolve())] = [st.st_size, st.st_mtime_ns]
    return {'sources':hashes, 'inputs_size_mtime':stats}


def prepare_paper_script(work, manifest, root, nominal=False, sweight=False):
    relative = Path('Systematics/Nominal/01_Nominal.sh' if nominal else
                    'Systematics/sWeight/01_sWeights.sh' if sweight else
                    'Systematics/D0Meson/01_paperSys.sh')
    saved = work/relative.with_suffix('.source.sh')
    target = work/relative
    make_dir(target.parent)
    if not saved.exists():
        source = Path(manifest['project'])/relative
        if not source.is_file(): raise RuntimeError('Missing D0 systematics script: '+str(source))
        shutil.copy2(str(source), str(saved))
    code = saved.read_text()
    if D0_MIN == 5:
        code = re.sub(r'(?m)^(SPLOT_MIN_PT_D0|MIN_PT_D0_SPLOT)=.*$', lambda m: m.group(1)+'=5', code)
    data = literal(uncomment((work/'config.h').read_text()), 'RealJetsFileData')
    code, n = re.subn(r'(?m)^INPUT_FILE=.*$', lambda m: 'INPUT_FILE='+shlex.quote(data), code)
    if n != 1: raise RuntimeError('Cannot adapt INPUT_FILE in 01_paperSys.sh')
    if not nominal and not sweight:
        code = code.replace('${SPLOT_MIN_PT_D0}', '${MIN_PT_D0_SPLOT}')
        code = code.replace('${SPLOT_MAX_PT_D0}', '${MAX_PT_D0_SPLOT}')
    # ICS production has no AREA sPlot output.
    code = '\n'.join(line for line in code.split('\n')
                     if not ('[[ -f ' in line and 'Output_AREA' in line))
    code, n = re.subn(r'(?m)^\s*UseCachedRM\s*=\s*(?:true|false);',
                     '  UseCachedRM = true;\n  CacheRMFileName = "./Output/CacheRM";', code)
    if n != 1:
        raise RuntimeError('Unexpected response setup in '+str(relative))
    code = re.sub(r'(?m)^(\s*FillStandardRM\s*=)\s*true;', r'\1 false;', code)
    if nominal:
        code = code.replace('UseCachedRM forced to false', 'UseCachedRM forced to true (pipeline cache)')
        code = code.replace('force full TTree response-matrix loading.', 'use the prepared pipeline response cache.')
        code = code.replace('This avoids reading the prepared CacheRM.root response histograms.',
                            'The nominal sPlot outputs are reused from the pipeline.')
    if manifest.get('splot_source'):
        begin=re.search(r'(?m)^echo "=+ PHASE 1:',code)
        end=re.search(r'(?m)^echo "=+ PHASE 2:',code)
        if not begin or not end or end.start() <= begin.start():
            raise RuntimeError('Cannot isolate sPlot phase in '+str(relative))
        replacement='echo "[shared sPlot] Using verified 1--10 outputs"\n'
        if nominal: replacement+='SPLOG="${SPLOT_LOG_DIR}/shared_splot.log"\n'
        code=code[:begin.start()]+replacement+code[end.start():]
    code = code.replace('command -v root ', 'command -v '+shlex.quote(root)+' ')
    code = code.replace('root -l -b -q', shlex.quote(root)+' -l -b -q')
    target.write_text(code)
    subprocess.run(['bash','-n',str(target)], check=True)
    return str(relative)



def prepare_binning(work, manifest, root, spectra_keys):
    """Snapshot scripts, generate plans without ROOT, and build independent scan stages."""
    scripts = []
    for relative in BINNING_SCRIPTS:
        saved = work/Path(relative).with_suffix('.source.sh')
        target = work/relative
        make_dir(saved.parent)
        if not saved.exists():
            source = Path(manifest['project'])/relative
            if not source.is_file(): raise RuntimeError('Missing binning script: '+str(source))
            shutil.copy2(str(source), str(saved))
        code = saved.read_text()
        if relative == BINNING_SCRIPTS[1] and "'nconst':" not in code:
            raise RuntimeError('Install the updated 02_BinningObservables.sh (nconst/l10). '
                               'For an existing run, update its saved .source.sh explicitly.')
        if "shutil.which('root')" not in code:
            raise RuntimeError('Unexpected ROOT selection in '+relative)
        code = code.replace("shutil.which('root')", repr(root))
        target.write_text(code)
        subprocess.run(['bash','-n',str(target)],check=True)
        scripts.append(relative)
    planbase = 'Systematics/Binning/pipeline_plans'
    jetplan = planbase+'/jetpt'
    run(root, work, 'plan_binning_jetpt',
        ['bash',scripts[0],str(D0_MIN),'10','--dry-run','--output',jetplan])
    run(root, work, 'plan_binning_observables',
        ['bash',scripts[1],str(D0_MIN),'10','all','--dry-run','--output-base',planbase])
    jet = json.loads((work/jetplan/'plan.json').read_text())
    dependencies = [('Output/CacheRM_' + RANGE_TAG + '.root'), 'Output/Output_ICS2.root',
                    'Output/Output_D02.root',
                    ('RhoInvest/output/RhoInvest_ICS_D0_' + RANGE_TAG + '_gRefFit2.root')]
    keys = spectra_keys+['CovStat_'+k for k in spectra_keys]
    scans = {}; stages = []; required = {}; plans = {}
    def need(key, axes):
        if key not in required: required[key] = [set() for _ in axes]
        for dest,edges in zip(required[key],axes): dest.update(edges)
    def response_keys(suffix, axes):
        need('hCacheMatch'+suffix,axes)
        if len(axes)==4:
            need('hCacheMiss'+suffix,[axes[2],axes[3]])
            need('hCacheFake'+suffix,[axes[0],axes[1]])
        else:
            need('hCacheMiss'+suffix,[axes[1]])
            need('hCacheFake'+suffix,[axes[0]])
    reco_pt = sorted(set(x for _,_,rs in jet['plan'] for r in rs for x in r))
    for c in range(3): response_keys('Pt_cent%d'%c,[reco_pt,jet['truth']])
    jetout = ('Systematics/Binning/scanJetPtFinalV2_' + RANGE_TAG)
    outputs = [(jetout+'/Output/OutputSpectrar%06d.root'%i,keys)
               for i in range(1,len(jet['plan'])+1)]
    stages.append(('binning_jetpt','07_binning_jetpt',scripts[0],
                   ['bash',scripts[0],str(D0_MIN),'10','--output',jetout], outputs, dependencies))
    scans['binning_jetpt'] = jetout
    plans['binning_jetpt'] = jet
    for number,(name,title) in enumerate(BINNING_OBSERVABLES,8):
        plan = json.loads((work/planbase/(('scan%s_' + RANGE_TAG)%title)/'observable_plan.json').read_text())
        plans['binning_'+name] = plan
        scan = ('Systematics/Binning/scan%s_' + RANGE_TAG)%title
        outputs = [(scan+'/nominal/Output/OutputSpectranominal.root',keys)]
        outputs += [(scan+'/Output/OutputSpectrar%06d.root'%i,keys)
                    for i in range(1,len(plan['variants'])+1)]
        stages.append(('binning_'+name,'%02d_binning_%s'%(number,name),scripts[1],
                       ['bash',scripts[1],str(D0_MIN),'10',name],outputs,dependencies))
        scans['binning_'+name] = scan
        idx = number-9  # z=-1, l11=0, ..., nconst=6, l10=7
        for c in range(3):
            rs = sorted(set(plan['reco_nominal'][c]+[x for v in plan['variants'] for x in v['edges']]))
            pts = sorted(set(reco_pt+plan['ptreco'][c]))
            truthpt = sorted(set(jet['truth']+plan['pttrue'][c]))
            response_keys('Pt_cent%d'%c,[pts,truthpt])
            suffix = 'PtZ_cent%d'%c if idx<0 else 'PtAng_cent%d_ang%d'%(c,idx)
            response_keys(suffix,[pts,rs,truthpt,plan['truth'][c]])
    # Every match/miss/fake axis is checked, including the 4D response axes.
    lines = ['#include <TFile.h>','#include <TH1.h>','#include <THnSparse.h>',
             '#include <TSystem.h>','#include <TMath.h>','#include <iostream>',
             'void check_binning_cache() {',
             ('TFile *f=TFile::Open("Output/CacheRM_' + RANGE_TAG + '.root");'),
             'if(!f || f->IsZombie() || f->TestBit(TFile::kRecovered)) {gSystem->Exit(1);return;}',
             'int missing=0;']
    for key,axes in sorted(required.items()):
        sparse = key.startswith('hCacheMatchPtZ_') or key.startswith('hCacheMatchPtAng_')
        typ = 'THnSparse' if sparse else 'TH1'
        lines += ['{ '+typ+' *h=dynamic_cast<'+typ+'*>(f->Get('+json.dumps(key)+'));',
                  'if(!h) {std::cerr << "Missing cache object: '+key+'" << std::endl;gSystem->Exit(2);return;}']
        for i,edges in enumerate(axes):
            axis = 'h->GetAxis(%d)'%i if sparse else ['h->GetXaxis()','h->GetYaxis()'][i]
            lines += ['{ double edges[]={'+','.join('%.12g'%x for x in sorted(edges))+'};',
                      'TAxis *ax='+axis+';',
                      'for(unsigned int j=0;j<sizeof(edges)/sizeof(double);++j) {bool found=false;',
                      'for(int b=1;b<=ax->GetNbins()+1;++b) if(TMath::Abs(ax->GetBinLowEdge(b)-edges[j])<1e-8) found=true;',
                      'if(!found) { if(missing<40) std::cerr << "'+key+' axis %d missing edge "'%i+
                      ' << edges[j] << std::endl; ++missing; } } }']
        lines += ['}']
    lines += ['f->Close();delete f;',
              'if(missing) {std::cerr << "Incompatible cache: " << missing << " missing edges. Rebuild cache with matching edges." << std::endl;gSystem->Exit(3);return;}',
              'std::cout << "BINNING_CACHE_OK" << std::endl;gSystem->Exit(0); }']
    macro = work/'Systematics/Binning/check_binning_cache.C'
    macro.write_text('\n'.join(lines)+'\n')
    return stages, scans, plans, required



def prepare_cache_header(work, required):
    """Only the cache-building macro includes this generated header.
    Keep the saved original header (and completed sPlot/gRefMult fingerprints) unchanged.
    """
    code = (work/'config_hist.h').read_text()
    original_function = function_body(code, 'MakeAngularCacheEdges')
    if original_function.count('std::sort(edges.begin(), edges.end());') != 1:
        raise RuntimeError('Unexpected MakeAngularCacheEdges implementation; cannot add planned edges.')
    extra = ['// Exact union of all planned observable edges (generated by run_final.py).']
    for idx in range(8):
        edges = set()
        for c in range(3):
            axes = required['hCacheMatchPtAng_cent%d_ang%d'%(c,idx)]
            edges.update(axes[1]); edges.update(axes[3])
        extra += ['if (iAng == %d) {'%idx,
                  'const Double_t plannedEdges[]={'+','.join('%.12g'%x for x in sorted(edges))+'};',
                  'edges.insert(edges.end(), plannedEdges, plannedEdges + sizeof(plannedEdges)/sizeof(Double_t));',
                  '}']
    modified = original_function.replace('std::sort(edges.begin(), edges.end());',
                                        '\n'.join(extra)+'\nstd::sort(edges.begin(), edges.end());')
    code = code.replace(original_function, modified, 1)
    report = {}
    # pT/z constructors use uniform grids. Refine them minimally, preserving every old edge.
    for label, keybase, axis in [('PtReco','Pt',0),('PtTrue','Pt',1),
                                 ('ZReco','PtZ',1),('ZTrue','PtZ',3)]:
        prefix = label[0].lower()+label[1:]
        count_name = 'n'+label+'Cache'
        pattern = r'(\bconst\s+Int_t\s+'+count_name+r'\s*=\s*)(\d+)(\s*;)'
        match = re.search(pattern, code)
        if not match: raise RuntimeError('Missing literal '+count_name+' in config_hist.h')
        old = int(match.group(2))
        def number(name):
            m = re.search(r'\bconst\s+Double_t\s+'+name+r'\s*=\s*([-+\d.eE]+)\s*;',code)
            if not m: raise RuntimeError('Missing literal cache boundary '+name)
            return Fraction(m.group(1))
        low, high = number(prefix+'Min'), number(prefix+'Max')
        count = old
        for c in range(3):
            for edge in required['hCacheMatch'+keybase+'_cent%d'%c][axis]:
                value = Fraction('%.12g'%edge)
                if value<low or value>high:
                    raise RuntimeError('Required '+label+' edge outside cache range: '+str(edge))
                denominator = ((value-low)/(high-low)).denominator
                count = count*denominator//gcd(count,denominator)
        if count>max(10000,old):
            raise RuntimeError('Uniform '+label+' cache would require %d bins; use variable edges instead.'%count)
        code = re.sub(pattern, lambda m:m.group(1)+str(count)+m.group(3),code,count=1)
        report[label] = {'old_bins':old,'cache_build_bins':count}
    target = work/'config_hist_cache.h'
    target.write_text('// GENERATED: cache build only; original config_hist.h is untouched.\n'+code)
    (work/'Systematics/Binning/cache_grid.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Cache grid: '+', '.join('%s %d -> %d'%(key,v['old_bins'],v['cache_build_bins'])
                                for key,v in report.items()),flush=True)
    print('Angular cache: added exact planned edges; see config_hist_cache.h',flush=True)


def check_binning_cache(root, work):
    run(root, work, 'check_binning_cache', 'Systematics/Binning/check_binning_cache.C')
    if 'BINNING_CACHE_OK' not in (work/'logs/check_binning_cache.log').read_text(errors='replace'):
        raise RuntimeError('Cache compatibility check did not finish; see logs/check_binning_cache.log')



def prepare_iterations(work, nominal_file):
    """Export existing it2/it3/it4 objects, with original names and covariances."""
    folder = ('Systematics/Iterations/scanIterations_' + RANGE_TAG)
    make_dir(work/folder/'Output')
    output = folder+'/Output/OutputSpectraIterations.root'
    required = []
    for index in (2,3,4):
        for obs in range(9):  # z + 8 angularity slots, including Nconst and lambda_0^1
            for cent in range(3):
                key = 'Lambda%d_%d_it%d_ICS'%(obs,cent,index)
                required += [key, 'CovStat_'+key,
                             'RCP_5_20_Lambda%d_%d_it%d_ICS'%(obs,cent,index)]
    macro = 'Systematics/Iterations/export_iterations.C'
    lines = ['#include <TFile.h>', '#include <TKey.h>', '#include <TString.h>',
             '#include <TNamed.h>', '#include <TSystem.h>', '#include <iostream>',
             'void export_iterations() {',
             'TFile *src=TFile::Open('+json.dumps(nominal_file)+',"READ");',
             'if(!src || src->IsZombie() || src->TestBit(TFile::kRecovered)) {gSystem->Exit(1);return;}']
    for key in required:
        lines += ['if(!src->Get('+json.dumps(key)+')) {std::cerr << "Missing iteration object: '+key+
                  ' (need 3, 4 and 5 iterations in nominal output)" << std::endl;gSystem->Exit(2);return;}']
    lines += ['TFile *dst=TFile::Open('+json.dumps(output)+',"RECREATE");',
              'if(!dst || dst->IsZombie()) {gSystem->Exit(3);return;}',
              'TIter keyIter(src->GetListOfKeys()); TKey *key=0;',
              'while((key=static_cast<TKey*>(keyIter()))) {',
              'TString name=key->GetName();',
              'if(!name.Contains("_it2_ICS") && !name.Contains("_it3_ICS") && !name.Contains("_it4_ICS")) continue;',
              'if(dst->GetKey(name.Data())) continue; // retain latest key cycle only',
              'TObject *obj=src->Get(name.Data()); if(!obj) {gSystem->Exit(4);return;}',
              'dst->cd(); if(obj->Write(name.Data(),TObject::kOverwrite)<=0) {gSystem->Exit(5);return;} }',
              'dst->cd(); TNamed mapping("IterationMapping","3=it2; nominal 4=it3; 5=it4; copied from '+nominal_file+'");',
              'mapping.Write(); dst->Close(); src->Close(); delete dst; delete src;',
              'std::cout << "ITERATIONS_EXPORT_OK" << std::endl; }']
    (work/macro).write_text('\n'.join(lines)+'\n')
    (work/folder/'summary.tsv').write_text(
        'role\titerations\tkey_index\troot_file\n'+
        '\n'.join('%s\t%d\tit%d\t%s'%(role,it,it-1,output)
                  for role,it in [('nominal',4),('minus',3),('plus',5)])+'\n')
    return ('iterations','17_iterations',macro,macro,[(output,required+['IterationMapping'])],[nominal_file])


def prior_block_bounds(code):
    # Mask comments without moving offsets into the original configuration.
    code = re.sub(r'"(?:\\.|[^"\\])*"|/\*[\s\S]*?\*/|//[^\n]*',
                  lambda m: m.group() if m.group().startswith('"')
                  else re.sub(r'[^\n]', ' ', m.group()), code)
    start = re.search(r'(?m)^\s*TH1D\s*\*\s*PriorShapeWeights\s*\[',code)
    if start is None:
        start = re.search(r'(?m)^\s*int\s+_usePriorShapeWeighting\s*=\s*0\s*;',code)
    if start is None: raise RuntimeError('Cannot locate prior configuration block')
    function = function_body(code,'getPriorShapeWeight')
    end = code.index(function)+len(function)
    if end<=start.start(): raise RuntimeError('Unexpected prior block order')
    return start.start(),end


def prepare_priors(work, manifest, config_source=None):
    folder = ('Systematics/PriorShape/scanPriorShape_' + RANGE_TAG)
    make_dir(work/folder/'Output')
    saved = work/'Systematics/PriorShape/analytic_prior_block.h'
    if config_source is not None or not saved.exists():
        source = Path(config_source).resolve() if config_source else work/'config.h'
        cfg = source.read_text()
        begin,end = prior_block_bounds(cfg)
        block = uncomment(cfg[begin:end])
        if 'PriorShapeWeights[' in block or re.search(r'TFile\s*::\s*Open',block):
            raise RuntimeError('Analytic prior definitions are required. On resume use '
                               '--prior-config config.h with your updated PROJECT config; '
                               'do not overwrite the saved run config.')
        for name in ('priorTiltLow','priorTiltHigh'):
            if not re.search(r'\b'+name+r'\s*\[\s*10\s*\]',block):
                raise RuntimeError('Expected '+name+'[10] in analytic prior config')
        if re.sub(r'\s+','',uncomment(function_body(block,'LoadPriorShapeWeights'))) != 'LoadPriorShapeWeights(){}':
            raise RuntimeError('Analytic LoadPriorShapeWeights must be empty')
        saved.write_text(block+'\n')
    block = saved.read_text()
    original_cfg = (work/'config.h').read_text()
    begin,end = prior_block_bounds(original_cfg)
    (work/'config_prior.h').write_text(original_cfg[:begin]+block+original_cfg[end:])
    hist = (work/'config_hist.h').read_text()
    hist,n = re.subn(r'#include\s+"config.h"','#include "config_prior.h"',hist)
    if n!=1: raise RuntimeError('Expected config.h include in config_hist.h')
    (work/'config_hist_prior.h').write_text(hist)
    code = (work/'Unfolding/Machine.C').read_text()
    # Inject a wrapper only for the dedicated prior macro. Fake template stays fixed.
    helper = '''
void FillPriorResponseFromCache(
    int iVariable, RooUnfoldResponse &response, CacheEntryKind kind,
    Double_t xr, Double_t yr, Double_t xt, Double_t yt,
    Double_t sumW, Double_t sumW2)
{
    Double_t factor = 1.0;
    if (kind != kCacheFake) {
        factor = getPriorShapeWeight(_usePriorShapeWeighting, xt, 0);
        if (iVariable > 0)
            factor *= getPriorShapeWeight(_usePriorShapeWeighting, yt, iVariable);
    }
    FillResponseFromCache(response, kind, xr, yr, xt, yt,
                          sumW * factor, sumW2 * factor * factor);
}
'''
    for name,index in [('BuildResponse1DFromCache','0'),('BuildResponse2DZFromCache','1'),
                       ('BuildResponse2DAngFromCache','iAng + 2')]:
        body = function_body(code,name)
        modified,n = re.subn(r'\bFillResponseFromCache\s*\(',
                             'FillPriorResponseFromCache('+index+', ',body)
        if n!=5: raise RuntimeError('Unexpected cache response builder: '+name)
        code = code.replace(body,modified,1)
    anchor = 'void BuildResponse1DFromCache('
    if code.count(anchor)!=1: raise RuntimeError('Cannot insert cached prior helper')
    code = code.replace(anchor,helper+'\n'+anchor,1)
    prohibition = r'if\s*\(\s*usePriorShapeWeighting\s*!=\s*0\s*&&\s*UseCachedRM\s*\)\s*\{[^{}]*exit\(1\);\s*\}'
    code,n = re.subn(prohibition,'// Cached prior weighting is implemented in FillPriorResponseFromCache.',code)
    if n!=1: raise RuntimeError('Unexpected cached prior guard in Machine.C')
    code,n = re.subn(r'void\s+Machine\s*\(','void MachinePrior(',code)
    if n!=1: raise RuntimeError('Cannot locate Machine entry point')
    for old,new in [('../config.h','../config_prior.h'),('../config_hist.h','../config_hist_prior.h')]:
        if code.count('"'+old+'"')!=1: raise RuntimeError('Unexpected include '+old)
        code = code.replace('"'+old+'"','"'+new+'"',1)
    # Prevent an override from accidentally double-weighting/rebuilding the cache.
    marker = '    ApplyOverrideMacro(OverrideMacro);'
    if code.count(marker)!=1: raise RuntimeError('Cannot guard prior-only mode')
    code = code.replace(marker,marker+'''
    if (!UseCachedRM || FillCacheRM || FillStandardRM || ClosureTest || crossClosure)
        throw std::runtime_error("Prior pipeline requires nominal cached response mode");
''',1)
    macro = 'Unfolding/MachinePrior.C'
    (work/macro).write_text(code)
    override = 'Systematics/PriorShape/pipeline_prior.C'
    (work/override).write_text('''{
  UseCachedRM = true;
  FillStandardRM = false;
  FillCacheRM = false;
  ClosureTest = false;
  crossClosure = false;
  useGRefWeight = true;
  SavePdfCanvases = false;
  CacheRMFileName = "./Output/CacheRM";
}
''')
    keys=[]
    for a in range(9):
        for c in range(3):
            name='Lambda%d_%d_it3_ICS'%(a,c)
            keys += [name,'CovStat_'+name,'RCP_5_20_'+name]
    stages=[]; records=['run_id\tcode\tvariation\troot_file']
    variants=[('nominal',0),('pt_plus',10),('pt_minus',11),('second_plus',20),('second_minus',21)]
    for i,(label,mode) in enumerate(variants,1):
        runid='r%06d'%i
        output=folder+'/Output/OutputSpectra'+runid+'.root'
        command=macro+'+(true,true,-30,4,0,"'+runid+('"' + (','+D0_ARGS+',') + '"')+override+'","'+folder+'",'+str(mode)+',0)'
        stages.append(('prior_'+label,'%02d_prior_%s'%(17+i,label),macro,command,[(output,keys)],
                       [('Output/CacheRM_' + RANGE_TAG + '.root'),'Output/Output_ICS2.root','Output/Output_D02.root',
                        ('RhoInvest/output/RhoInvest_ICS_D0_' + RANGE_TAG + '_gRefFit2.root')]))
        records.append('%s\t%d\t%s\t%s'%(runid,mode,label,output))
    (work/folder/'summary.tsv').write_text('\n'.join(records)+'\n')
    (work/folder/'README.txt').write_text(
        'Analytic prior scan from the nominal cache. Weights evaluated at fine-cache truth bin centers.\n'
        'Matched and miss sums scale by w, variances by w^2. All fake contributions stay nominal.\n'
        'Second-variable tilt acts on the corresponding variable independently in each response.\n'
        'r000001 is an untilted control; compare to the systematic nominal before using the scan.\n')
    return stages


def pipeline(root, work, check_only=False, start=None, prior_config=None):
    if not (work/'manifest.json').is_file():
        raise RuntimeError('Not a pipeline workspace: '+str(work))
    with (work/'.pipeline.lock').open('a') as lock:
        try: fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError: raise RuntimeError('Another pipeline is running in '+str(work))
        execute_pipeline(root, work, check_only, start, prior_config)


def execute_pipeline(root, work, check_only, start, prior_config):
    print('Workspace: '+str(work), flush=True)
    manifest = json.loads((work/'manifest.json').read_text())
    set_range(manifest['D0_range'][0])
    paper_input = Path(paper_systematics_input((work/'config.h').read_text()))
    if not paper_input.is_absolute(): paper_input = work/paper_input
    paper_input = paper_input.resolve()
    if not paper_input.is_file(): raise RuntimeError('Missing D0 systematics: '+str(paper_input))
    # Derive the active file from the loader, not from old diagnostic strings.
    manifest['inputs'] = {k:v for k,v in manifest['inputs'].items()
                          if Path(v).name != 'SysErrorsPaper.root'}
    if str(paper_input) not in manifest['inputs'].values():
        manifest['inputs'][str(paper_input)] = str(paper_input)
    # Comparison files are currently opened unconditionally by Machine.C.
    for name in ('OutputFile.root', '4.root', 'komp.root'):
        path = work/'Data'/name
        manifest['inputs'][str(path)] = str(path.resolve())
    checks = [(p, paper_systematics_keys() if Path(p).resolve()==paper_input else [])
              for p in manifest['inputs'].values()]
    root_check(root, work, checks, 'check_inputs')
    if check_only:
        print('Input checks passed. No analysis was started.'); return
    state_path = work/'pipeline_state.json'
    state = json.loads(state_path.read_text()) if state_path.exists() else {}
    # Migration from v1: adopt only completed sPlot/weights, never old Machine without cache.
    legacy_time = (work/'COMPLETE').stat().st_mtime_ns if not state and (work/'COMPLETE').exists() else 0
    spectra_keys = ['Lambda{}_{}_it3_ICS'.format(a,c) for a in range(1,9) for c in range(3)]
    cache_keys = []
    for c in range(3):
        for kind in ['Match','Miss','Fake']:
            cache_keys += ['hCache'+kind+'Pt_cent'+str(c), 'hCache'+kind+'PtZ_cent'+str(c)]
            cache_keys += ['hCache'+kind+'PtAng_cent{}_ang{}'.format(c,a) for a in range(8)]
    binning_stages, binning_scans, binning_plans, required_edges = prepare_binning(work, manifest, root, spectra_keys)
    prepare_cache_header(work, required_edges)
    # Generate a cache-only entry point from the saved source. Original is not edited.
    original = (work/'Unfolding/Machine.C').read_text()
    generated, n = re.subn(r'void\s+Machine\s*\(', 'void MachineCacheOnly(', original)
    if n != 1: raise RuntimeError('Cannot locate Machine entry point for cache-only run')
    # Exit LoadDataMC immediately AFTER successful cache serialization, before response QA.
    marker = re.search(r'if\s*\(FillCacheRM\)\s*\{\s*TFile\s*\*fCache', generated)
    if not marker: raise RuntimeError('Cannot locate cache writer; saved Machine.C changed')
    pos = generated.find('fCache->Close();', marker.end())
    if pos < 0: raise RuntimeError('Cannot locate cache close')
    pos += len('fCache->Close();')
    generated = generated[:pos]+'\n        return; // pipeline cache-only: skip response QA\n'+generated[pos:]
    generated, n = re.subn(r'(?m)^(\s*)LoadDataMC\(\);',
                           r'\1LoadDataMC();\n\1return; // pipeline cache-only: no unfolding', generated)
    if n != 1: raise RuntimeError('Cannot locate unique LoadDataMC call in Machine')
    generated, n = re.subn(r'(#\s*include\s*["<](?:\.\./)?)config_hist\.h([">])',
                           r'\1config_hist_cache.h\2',generated)
    if n != 1: raise RuntimeError('Expected one config_hist.h include in Machine.C')
    (work/'Unfolding/MachineCacheOnly.C').write_text(generated)
    common = ('  UseCachedRM = false;\n  ClosureTest = false;\n'
              '  crossClosure = false;\n  useGRefWeight = true;\n'
              '  CacheRMFileName = "./Output/CacheRM";\n')
    (work/'pipeline_cache.C').write_text('{\n'+common+
        '  FillStandardRM = false;\n  FillCacheRM = true;\n  SavePdfCanvases = false;\n}\n')
    weights = ('RhoInvest/output/RhoInvest_ICS_D0_' + RANGE_TAG + '_gRefFit2.root')
    splot_files = [('Output/Output_ICS2.root', []), ('Output/Output_D02.root', [])]
    nominal_macro = prepare_paper_script(work, manifest, root, nominal=True)
    nominal_scan = ('Systematics/Nominal/scanNominal_' + RANGE_TAG)
    nominal_outputs = [(nominal_scan+'/Output/OutputSpectrar000001.root',
                        spectra_keys+['CovStat_'+k for k in spectra_keys])]
    paper_macro = prepare_paper_script(work, manifest, root)
    paper_scan = ('Systematics/D0Meson/scanPaperSys_' + RANGE_TAG)
    paper_outputs = [(paper_scan+'/Output/OutputSpectrar{:06d}.root'.format(i),
                      spectra_keys+['CovStat_'+k for k in spectra_keys]) for i in range(1,16)]
    sweight_macro = prepare_paper_script(work, manifest, root, sweight=True)
    sweight_scan = ('Systematics/sWeight/scanSWeight_' + RANGE_TAG)
    sweight_outputs = [(sweight_scan+'/Output/OutputSpectrar{:06d}.root'.format(i),
                        spectra_keys+['CovStat_'+k for k in spectra_keys]) for i in range(1,8)]
    stages = [
        ('splot', '01_splot', 'sPlot/Simple_splot.C',
         ('sPlot/Simple_splot.C++(0,"Output","Output2"' + (','+D0_ARGS+',') + '0)'), splot_files, []),
        ('grefmult', '02_grefmult', 'RhoInvest/RhoInvest.C',
         ('RhoInvest/RhoInvest.C' + ('('+D0_ARGS+',') + '-1e9,1e9,"","",120,600,200,100,2)'),
         [(weights, ['gRefExtraWeight_code'+str(c) for c in range(9)])], [x[0] for x in splot_files]),
        ('cache', '03_cache', 'Unfolding/MachineCacheOnly.C',
         ('Unfolding/MachineCacheOnly.C++(true,true,-30,4,0,"cachebuild"' + (','+D0_ARGS+',') + '"pipeline_cache.C","CacheBuild",0,0)'),
         [(('Output/CacheRM_' + RANGE_TAG + '.root'),cache_keys)], [weights]+[x[0] for x in splot_files]),
        ('nominal', '04_nominal', nominal_macro,
         ['bash',nominal_macro,str(D0_MIN),'10'], nominal_outputs,
         [weights,('Output/CacheRM_' + RANGE_TAG + '.root')]+[x[0] for x in splot_files]),
        ('d0meson', '05_d0meson', paper_macro,
         ['bash',paper_macro,str(D0_MIN),'10'], paper_outputs,
         [weights,('Output/CacheRM_' + RANGE_TAG + '.root')]+[x[0] for x in splot_files]),
        ('sweight', '06_sweight', sweight_macro,
         ['bash',sweight_macro,str(D0_MIN),'10'], sweight_outputs,
         [weights,('Output/CacheRM_' + RANGE_TAG + '.root')]+[x[0] for x in splot_files])]

    stages.extend(binning_stages)
    stages.append(prepare_iterations(work, nominal_outputs[0][0]))

    stages.extend(prepare_priors(work, manifest, prior_config))
    jets_stages, jets_headers = prepare_jets_reco(work, manifest)
    if manifest.get('splot_source'):
        shared_paths=import_shared_splots(root,work,manifest)
        updated=[]
        for short,stage,macro,command,outputs,deps in stages+jets_stages:
            if short=='splot' or short.startswith('jetsreco_splot_'):
                command=[sys.executable,'-c','print("Using shared sPlot outputs from 1--10")']
                deps=deps+[str(Path(manifest['splot_source'])/name) for name,_ in outputs]
            if short in ('d0meson','sweight','nominal'):
                deps=deps+shared_paths
            updated.append((short,stage,macro,command,outputs,deps))
        stages=updated
    else:
        stages.extend(jets_stages)
    jet_inputs = sorted(set(dep for item in jets_stages for dep in item[5] if Path(dep).is_absolute()))
    root_check(root, work, [(path,[]) for path in jet_inputs], 'check_jetsreco_inputs')
    combine_stage, combine_sources = prepare_systematics_combination(work,manifest,root,stages)
    stages.append(combine_stage)
    stages.append(prepare_effective_radii(work, manifest, combine_stage, stages))
    if not NO_PLOTS: stages.append(prepare_final_plots(work, manifest, combine_stage))

    dirty = False
    for short, stage, macro, command, outputs, deps in stages:
        if start == short: dirty = True
        sig = signature(work, manifest, macro, deps)
        sig['command'] = command
        if short == 'combine':
            for dep in combine_sources+[('Systematics/Combined_' + RANGE_TAG + '/combiner_config.json')]:
                if (work/dep).is_file():
                    sig['sources'][dep] = hashlib.sha256((work/dep).read_bytes()).hexdigest()
        if short.startswith('jetsreco_'):
            for dep in jets_headers:
                sig['sources'][dep] = hashlib.sha256((work/dep).read_bytes()).hexdigest()
        if short.startswith('prior_'):
            for dep in ['config_prior.h','config_hist_prior.h','Systematics/PriorShape/pipeline_prior.C']:
                sig['sources'][dep] = hashlib.sha256((work/dep).read_bytes()).hexdigest()
        if short == 'cache':
            sig['override'] = (work/'pipeline_cache.C').read_text()
            sig['sources']['config_hist_cache.h'] = hashlib.sha256((work/'config_hist_cache.h').read_bytes()).hexdigest()
        if short in ('nominal','d0meson','sweight') or short in binning_scans:
            for dep in ['sPlot/Simple_splot.C','Unfolding/Machine.C']:
                sig['sources'][dep] = hashlib.sha256((work/dep).read_bytes()).hexdigest()
        if short in binning_scans:
            sig['binning_plan'] = binning_plans[short]
        record = state.get(short, {})
        output_stats = {p: [(work/p).stat().st_size, (work/p).stat().st_mtime_ns]
                        for p,_ in outputs if (work/p).is_file()}
        reuse = (not dirty and record.get('signature') == sig and
                 record.get('outputs') == output_stats and len(output_stats)==len(outputs))
        if not dirty and legacy_time and short in ('splot','grefmult'):
            # Without v2 fingerprints, require original v1 completion and no newer inputs/sources.
            paths = [work/'config.h',work/'config_hist.h',work/macro]
            paths += [Path(p) for p in manifest['inputs'].values()]
            paths += [work/p for p,_ in outputs]
            old_check = work/'logs'/('check_splot.log' if short=='splot' else 'check_weights.log')
            reuse = (old_check.exists() and 'PIPELINE_CHECK_OK' in old_check.read_text() and
                     all(p.is_file() and p.stat().st_mtime_ns<=legacy_time for p in paths))
            if reuse: print('[migration] Adopting completed v1 '+short+' (mtime check; no old fingerprints).')
        if reuse:
            check_stage_outputs(root, work, outputs, short)
            print('[resume] '+short+' verified -> skip', flush=True)
        else:
            if short in binning_scans:
                # Scan scripts have no partial resume: preserve a failed/old scan before rerunning.
                scan = work/binning_scans[short]
                if scan.exists():
                    backup = scan.with_name(scan.name+'_previous_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
                    scan.rename(backup)
            if short in ('nominal','d0meson','sweight'):
                scan = work/{'nominal':nominal_scan, 'd0meson':paper_scan, 'sweight':sweight_scan}[short]
                # Shell has per-variation resume. Reuse it only with identical dependencies.
                previous = state.get(short+'_pending')
                if scan.exists() and (dirty or previous != sig):
                    backup = scan.with_name(scan.name+'_previous_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
                    scan.rename(backup)
                # Nominal sPlot already verified by the pipeline: do not rewrite its outputs.
                done = scan/('splot_logs/splot_sys0_nominal.done' if short != 'd0meson'
                             else 'paperSys_logs/paperSys_sys0_nominal.done')
                make_dir(done.parent); done.touch()
                state[short+'_pending'] = sig
            dirty = True
            if (work/'COMPLETE').exists(): (work/'COMPLETE').unlink()
            # Invalidate this and downstream markers BEFORE starting a process.
            remaining = False
            for item in stages:
                if item[0] == short: remaining = True
                if remaining: state.pop(item[0], None)
            state_path.write_text(json.dumps(state,indent=2))
            run(root, work, stage, command)
            check_stage_outputs(root, work, outputs, short)
        if short == 'combine':
            dep=('Systematics/Combined_' + RANGE_TAG + '/combiner_config.json')
            sig['sources'][dep] = hashlib.sha256((work/dep).read_bytes()).hexdigest()
        state[short] = {'signature':sig,
                        'outputs':{p:[(work/p).stat().st_size,(work/p).stat().st_mtime_ns] for p,_ in outputs}}
        if short in ('nominal','d0meson','sweight'): state.pop(short+'_pending',None)
        tmp = work/'pipeline_state.tmp'
        tmp.write_text(json.dumps(state,indent=2)); tmp.replace(state_path)
        if short == 'cache': check_binning_cache(root, work)
    manifest['cache'] = ('Output/CacheRM_' + RANGE_TAG + '.root; fresh TTree response, saved with current weights')
    (work/'manifest.json').write_text(json.dumps(manifest,indent=2))
    (work/'COMPLETE').write_text('sPlot -> gRefMult -> cache-only -> cached Nominal -> D0Meson -> sWeight -> Unfolding binning (jet pT + 9 observables) -> iterations 3/4/5 -> analytic prior scans -> jet reconstruction -> combined systematics (plots unless --no-plots; see scan README for TEST ONLY status); output checks passed\n')
    print('DONE: '+str(work/nominal_outputs[0][0]))
    print('CACHE: '+str(work/('Output/CacheRM_' + RANGE_TAG + '.root')))
    print('SYSTEMATICS NOMINAL: '+str(work/nominal_scan/'Output'))
    print('D0 SYSTEMATICS: '+str(work/paper_scan/'Output'))
    print('SWEIGHT SYSTEMATICS: '+str(work/sweight_scan/'Output'))
    print('UNFOLDING BINNING: '+str(work/'Systematics/Binning'))
    print('ITERATIONS: '+str(work/('Systematics/Iterations/scanIterations_' + RANGE_TAG + '/Output/OutputSpectraIterations.root')))
    if not NO_PLOTS: print('FINAL PLOTS: '+str(work/('Systematics/Combined_' + RANGE_TAG + '/FinalPlots/D0Pt_' + RANGE_TAG)))
    print('COMBINED SYSTEMATICS: '+str(work/combine_stage[4][0][0]))
    print('JET RECONSTRUCTION: '+str(work/('Systematics/JetsReco/scanJetsReco_' + RANGE_TAG + '/Output')))
    print('PRIORS: '+str(work/('Systematics/PriorShape/scanPriorShape_' + RANGE_TAG + '/Output')))


def make_dir(path):
    path.mkdir(parents=True, exist_ok=True)
    return path


if __name__ == '__main__':
    try:
        main()
    except (RuntimeError, OSError) as exc:
        print('ERROR: '+str(exc), file=sys.stderr)
        sys.exit(1)
