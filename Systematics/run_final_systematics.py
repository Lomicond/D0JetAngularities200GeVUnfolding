#!/usr/bin/env python3
"""Combine completed run_final outputs, without rerunning sPlot or unfolding.
Run from the project: python3 Systematics/run_final_systematics.py --run FinalRuns/<run>
The generated configs and snapshotted existing builders live inside that run.
"""
import argparse
import copy
import csv
import hashlib
import importlib.util
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

OBS = [('z','z','scanZ'),('l11','#lambda^{1}_{1}','scanL11'),
       ('l15','#lambda^{1}_{1.5}','scanL11p5'),('l21','#lambda^{1}_{2}','scanL12'),
       ('l31','#lambda^{1}_{3}','scanL13'),('l051','#lambda^{1}_{0.5}','scanL10p5'),
       ('pTD','P_{T}^{D}','scanPTD'),('nconst','N_{const}','scanNconst'),
       ('l10','#lambda^{1}_{0}','scanL10')]
TOOLS = ['systematics_components_builder_v*.py','systematics_components_wide_builder_v*.py',
         'systematics_final_combiner_v*.py','systematics_final_combiner_gui_config_v*.json']


def latest(folder, pattern):
    candidates=list(folder.glob(pattern))
    if not candidates:
        raise RuntimeError('Missing '+str(folder/pattern))
    return max(candidates,key=lambda p:int(re.search(r'_v(\d+)\.',p.name).group(1)))


def snapshot_tools(project, out):
    tools=out/'tools'; tools.mkdir(parents=True,exist_ok=True)
    index=tools/'index.json'
    if index.exists():
        names=json.loads(index.read_text())
    else:
        names={}
        for pattern in TOOLS:
            source=latest(project/'Systematics',pattern)
            shutil.copy2(str(source),str(tools/source.name))
            names[pattern]=source.name
        index.write_text(json.dumps(names,indent=2)+'\n')
    paths={k:tools/v for k,v in names.items()}
    for path in paths.values():
        if not path.is_file(): raise RuntimeError('Missing snapshot '+str(path))
    return paths


def module(path,name):
    spec=importlib.util.spec_from_file_location(name,str(path))
    mod=importlib.util.module_from_spec(spec); sys.modules[name]=mod
    spec.loader.exec_module(mod)
    return mod


def table(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter='\t'))


def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2)+'\n')


def spectra(work,folder,runid):
    return str(work/'Systematics'/folder/'Output'/('OutputSpectra'+runid+'.root'))


def group(source,variants):
    return {'source_group':source,'variations':variants,'component_type':'variation'}


def variation(source,label,file,code='',iteration=4):
    return dict(source_name=source,variation_name=label,file=file,
                variation_code=str(code),iteration=iteration)


def range_tag(work):
    selected=json.loads((work/'manifest.json').read_text()).get('D0_range')
    if selected not in ([1,10],[5,10]): raise RuntimeError('Unsupported D0 range in manifest')
    return str(selected[0])+'_10'


def make_configs(work,out,tools):
    tag=range_tag(work)
    nominal=spectra(work,'Nominal/scanNominal_'+tag,'r000001')
    jobs=[]; extra={}
    for i,(label,kind,scan) in enumerate(OBS):
        for rcp in (False,True):
            result=('RCP 5-20 ' if rcp else '')+kind
            jobs.append(dict(label=('RCP_'+label+'_5_20' if rcp else label),
                             result_kind=result,observable_pretty=result,centralities=[0,1,2]))
            extra[result]=('RCP_5_20_' if rcp else '')+'Lambda'+str(i)
    cfg=dict(project_dir=str(work),strict=True,method='ICS',iteration=4,
             jobs=jobs,extra_hist_map=extra,
             nominal={'file':nominal,'include_iteration_variations':False},
             groups=[],binning={'enabled':True,'sources':[]},
             output_tsv=str(out/'components.tsv'),output_csv=str(out/'components.csv'))
    cfg['groups'].append(group('Nominal',[
        variation('iteration','iteration_minus_1',str(work/('Systematics/Iterations/scanIterations_'+tag+'/Output/OutputSpectraIterations.root')),iteration=3),
        variation('iteration','iteration_plus_1',str(work/('Systematics/Iterations/scanIterations_'+tag+'/Output/OutputSpectraIterations.root')),iteration=5)]))
    labels=['cheby2_bkg','double_gauss_sig','student_t_sig','narrow_fit_range','wide_fit_range','zeroed_negative_bins']
    cfg['groups'].append(group('sWeight',[variation(label,label,spectra(work,'sWeight/scanSWeight_'+tag,'r%06d'%(i+2)),i+1) for i,label in enumerate(labels)]))
    labels=['tpc_track','pid','single_track','topo_eff','double_counting','vertex_correction','secondary_track']
    cfg['groups'].append(group('D0Meson',[
        variation(label,label+('_up' if direction==0 else '_down'),
                  spectra(work,'D0Meson/scanPaperSys_'+tag,'r%06d'%(2+2*i+direction)),7+2*i+direction)
        for i,label in enumerate(labels) for direction in (0,1)]))
    prior=group('PriorShape',[
        variation(source,label,spectra(work,'PriorShape/scanPriorShape_'+tag,'r%06d'%(i+2)),code)
        for i,(source,label,code) in enumerate([
            ('prior_shape_first_variable','pt_plus',10),('prior_shape_first_variable','pt_minus',11),
            ('prior_shape_second_variable','second_plus',20),('prior_shape_second_variable','second_minus',21)])])
    jets_labels=['jet_rec_efficiency_minus','jet_rec_efficiency_plus','jet_nHitsFit13',
                 'jet_nHitsFit17','jet_kTDrop','jet_DCAMinus','jet_DCAPlus','jet_hadronicCorr']
    jets=group('JetsReco',[variation(label,label,spectra(work,'JetsReco/scanJetsReco_'+tag,'r%06d'%(i+2)),21+i)
                           for i,label in enumerate(jets_labels)])
    # Each control was unfolded by the same code path as its variations.
    controls={
        'PriorShape':{'reference':spectra(work,'PriorShape/scanPriorShape_'+tag,'r000001'),'group':prior},
        'JetsReco':{'reference':spectra(work,'JetsReco/scanJetsReco_'+tag,'r000001'),'group':jets}}
    counts={}
    for source in ['binning_first_variable','binning_second_variable']:
        scan_map={}
        for label,kind,scan_name in OBS:
            scan=work/'Systematics/Binning'/('scanJetPtFinalV2_'+tag if source=='binning_first_variable' else scan_name+'_'+tag)
            rows=table(scan/'summary.tsv')
            if source=='binning_first_variable':
                rows=[r for r in rows if r.get('reco_reference',r.get('trend',''))!='nominal']
            ids=[r['run_id'] for r in rows]
            if not ids or len(ids)!=len(set(ids)):
                raise RuntimeError('Empty/duplicate binning variation list: '+str(scan))
            # Adapter tables exclude the nominal jet-pT run from RMS.
            # No additional stability/endpoint selection: use all planned runs.
            adapter=out/'binning_inputs'/source/label; adapter.mkdir(parents=True,exist_ok=True)
            with (adapter/'summary.tsv').open('w') as f:
                f.write('run_id\n'+'\n'.join(ids)+'\n')
            with (adapter/'stability.tsv').open('w') as f:
                f.write('run_id\tcent\tdim\tobservable\taxis\tworst_bin_pct\tmean_abs_drift_pct\trms_drift_pct\tweighted_drift_pct\n')
                for rid in ids:
                    for cent in range(3): f.write('%s\t%d\t2D\t%s\tvar\tnan\tnan\tnan\tnan\n'%(rid,cent,kind))
            # Point ROOT paths back to the real scan, never copy spectra.
            for rid in ids:
                path=scan/'Output'/('OutputSpectra'+rid+'.root')
                if not path.is_file(): raise RuntimeError('Missing binning result '+str(path))
            scan_map[label]=str(adapter)
            counts[(source,label)]=len(ids)
            # Absolute real file path is encoded in the adapter via symlink.
            output=adapter/'Output'
            if not output.exists(): output.symlink_to(scan/'Output',target_is_directory=True)
            elif output.resolve()!=(scan/'Output').resolve(): raise RuntimeError('Unexpected adapter '+str(output))
        cfg['binning']['sources'].append(dict(
            source_group='Binning',source_name=source,scan_dir_map=scan_map,
            summary='{scan_dir}/summary.tsv',stability='{scan_dir}/stability.tsv',
            file_pattern='{scan_dir}/Output/OutputSpectra{run_id}.root',
            aggregate_modes=['rms'],selection={'cent':'{cent}'},
            true_range_filter={'enabled':False},reco_range_filter={'enabled':False}))
    inputs=json.loads((work/'Systematics/JetsReco/pipeline_inputs.json').read_text())
    test_only=inputs['test_only']
    suffix='_TEST_ONLY' if test_only else ''
    final=out/('final_systematics'+suffix+'_'+tag+'.root')
    comb=copy.deepcopy(json.loads(tools[TOOLS[3]].read_text()))
    comb.update(project_dir=str(work),input=str(out/'components.tsv'),
                output_tsv=str(out/'final_systematics.tsv'),output_csv=str(out/'final_systematics.csv'),
                details_tsv=str(out/'barlow_details.tsv'),output_root=str(final),write_root=True)
    changes={
        'jetsreco_jet_dca':['jet_DCAMinus','jet_DCAPlus'],
        'jetsreco_jet_rec_efficiency':['jet_rec_efficiency_minus','jet_rec_efficiency_plus']}
    for g in comb['groups']:
        if g['name'] in changes:
            g['select']['source_name']=changes[g['name']]
            g['combine_variations']='max_abs'
            g['notes']='Max absolute deviation of paired minus/plus variations after configured Barlow correction.'
        g['apply_barlow']=g.get('select',{}).get('source_group')=='JetsReco'
    comb['total']['include_stat']=False
    comb.setdefault('plots',{})['output_dir']=str(out/'plots')
    dump(out/'components_config.json',cfg)
    dump(out/'control_references.json',controls)
    # Preserve user choices once generated. Paths/mapping changes require a fresh config.
    config=out/'combiner_config.json'
    if config.exists():
        saved=json.loads(config.read_text())
        if saved['groups']!=comb['groups'] or saved.get('barlow')!=comb.get('barlow'):
            # Config is editable; retain physics choices and refresh output paths.
            comb=saved
            comb.update(project_dir=str(work),input=str(out/'components.tsv'),
                        output_root=str(final),output_tsv=str(out/'final_systematics.tsv'),
                        output_csv=str(out/'final_systematics.csv'),details_tsv=str(out/'barlow_details.tsv'))
    dump(config,comb)
    dump(out/'run_info.json',dict(test_only=test_only,run=str(work),final_root=str(final),
        binning_nominal_excluded=True,reference_policy='JetsReco/PriorShape use their own untilted controls; other sources use the common nominal.',
        normalization_uncertainties='No additional Ncoll or branching-ratio uncertainty added here.',
        source_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in tools.values()}))
    return cfg,controls,counts,comb


def check_state(work):
    state=json.loads((work/'pipeline_state.json').read_text())
    # Check all spectra-producing stages needed below; cache itself is not reread.
    needed=['nominal','d0meson','sweight','iterations','binning_jetpt']+[
        'binning_'+x for x in ['z','l11','l11p5','l12','l13','l10p5','ptd','nconst','l10']]+[
        'prior_'+x for x in ['nominal','pt_plus','pt_minus','second_plus','second_minus']]+[
        'jetsreco_'+x for x in ['nominal','trackEffMinus','trackEffPlus','nHitsFitMinus','nHitsFitPlus','kTDrop','DcaMinus','DcaPlus','hadrCorr']]
    for name in needed:
        record=state.get(name)
        if not record or not record.get('outputs'): raise RuntimeError('Incomplete stage: '+name)
        for file,expected in record['outputs'].items():
            path=work/file
            if not path.is_file() or [path.stat().st_size,path.stat().st_mtime_ns]!=expected:
                raise RuntimeError('Changed or missing output of '+name+': '+str(path))


def build_tables(builder,cfg,controls,counts,out):
    import pandas as pd
    frames=[builder.build_components(cfg)]
    for name,control in controls.items():
        cc=copy.deepcopy(cfg); cc['binning']={'enabled':False}
        cc['nominal']={'file':control['reference'],'include_iteration_variations':False}
        cc['groups']=[control['group']]
        frame=builder.build_components(cc)
        frames.append(frame[frame.source_group==name])
    df=pd.concat(frames,ignore_index=True)
    # Do not let a missing variation silently reduce RMS or omit a source.
    expected={('Nominal','iteration'):2,('PriorShape','prior_shape_first_variable'):2,
              ('PriorShape','prior_shape_second_variable'):2}
    for g in cfg['groups']+ [c['group'] for c in controls.values()]:
        for v in g['variations']:
            key=(g['source_group'],v['source_name'])
            expected[key]=sum(x['source_name']==v['source_name'] for x in g['variations'])
    for job in cfg['jobs']:
        label=job['label']; base=re.sub(r'^RCP_(.*)_5_20$',r'\1',label)
        for cent in range(3):
            block=df[(df.job_label==label)&(df.centrality==cent)]
            nominal=block[block.component_type=='nominal']
            if nominal.empty: raise RuntimeError('Missing nominal rows '+label)
            for binid in nominal['bin']:
                b=block[block['bin']==binid]
                for (sg,sn),n in expected.items():
                    if len(b[(b.source_group==sg)&(b.source_name==sn)])!=n:
                        raise RuntimeError('Missing/duplicate variations: '+str((label,cent,binid,sg,sn)))
                for source in ['binning_first_variable','binning_second_variable']:
                    rows=b[(b.source_group=='Binning')&(b.source_name==source)]
                    # Zero nominal bins cannot have a relative uncertainty.
                    if len(rows)!=1: raise RuntimeError('Missing RMS row '+str((label,cent,binid,source)))
                    if float(nominal[nominal['bin']==binid].iloc[0].nominal_value)!=0 and int(rows.iloc[0].n_variations)!=counts[(source,base)]:
                        raise RuntimeError('Incomplete RMS sample '+str((label,cent,binid,source)))
    builder.write_outputs(df,cfg)
    # Record control vs common nominal differences, without treating them as systematics.
    records=[]
    for job in cfg['jobs']:
        for cent in range(3):
            hist=builder.build_hist_name(job['result_kind'],cent,4,'ICS',cfg['extra_hist_map'])
            nom=builder.load_hist(Path(cfg['nominal']['file']),hist)
            for name,control in controls.items():
                h=builder.load_hist(Path(control['reference']),hist)
                if len(h.edges)!=len(nom.edges) or not __import__('numpy').allclose(h.edges,nom.edges,rtol=0,atol=1e-10):
                    raise RuntimeError('Control has different truth binning: '+hist)
                for i,(a,b) in enumerate(zip(nom.values,h.values)):
                    records.append(dict(group=name,hist=hist,bin=i+1,nominal=float(a),control=float(b),
                                        ratio=float(b/a) if a else float('nan')))
    pd.DataFrame(records).to_csv(out/'control_vs_nominal.tsv',sep='\t',index=False)
    return df


def preserve_nominal(work,out,cfg,comb,root):
    final=Path(comb['output_root'])
    macro=out/'copy_nominal_covariances.C'
    status='TEST_ONLY' if '_TEST_ONLY_' in final.name else 'PRODUCTION_INPUTS'
    macro.write_text('''{
 TFile *src=TFile::Open(%s);
 TFile *dst=TFile::Open(%s,"UPDATE");
 if(!src || src->IsZombie() || !dst || dst->IsZombie()) {gSystem->Exit(2);return;}
 TDirectory *dir=dst->GetDirectory("NominalUnfolding");
 if(!dir) dir=dst->mkdir("NominalUnfolding");
 TIter keyIter(src->GetListOfKeys()); TKey *key=0;
 int ncov=0;
 while((key=(TKey*)keyIter())) {
   TString name=key->GetName();
   if(!name.Contains("_it3_ICS")) continue;
   if(!name.BeginsWith("CovStat_") && !name.BeginsWith("Lambda") && !name.BeginsWith("RCP_")) continue;
   if(dir->GetKey(name)) continue;
   TObject *obj=src->Get(name); if(!obj) {gSystem->Exit(3);return;}
   dir->cd(); if(obj->Write(name,TObject::kOverwrite)<=0) {gSystem->Exit(4);return;}
   if(name.BeginsWith("CovStat_Lambda")) ++ncov;
 }
 if(ncov<27) {gSystem->Exit(5);return;}
 dst->cd(); TNamed marker("PipelineStatus",%s); marker.Write("",TObject::kOverwrite);
 dst->Close(); src->Close();
 std::cout << "COVARIANCE_COPY_OK" << std::endl;
 gSystem->Exit(0);
}
'''%(json.dumps(cfg['nominal']['file']),json.dumps(str(final)),json.dumps(status)))
    result=subprocess.run([root,'-l','-b','-q',str(macro)],cwd=str(work),
                          stdout=subprocess.PIPE,stderr=subprocess.STDOUT,universal_newlines=True)
    (out/'copy_nominal_covariances.log').write_text(result.stdout)
    if result.returncode or 'COVARIANCE_COPY_OK' not in result.stdout:
        raise RuntimeError('Could not preserve nominal covariance: '+str(out/'copy_nominal_covariances.log'))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--run',required=True,type=Path)
    ap.add_argument('--root',default='root')
    ap.add_argument('--prepare-only',action='store_true')
    args=ap.parse_args()
    work=args.run.resolve(); manifest=json.loads((work/'manifest.json').read_text())
    tag=range_tag(work)
    check_state(work)
    out=work/('Systematics/Combined_'+tag); out.mkdir(parents=True,exist_ok=True)
    tools=snapshot_tools(Path(manifest['project']),out)
    cfg,controls,counts,comb=make_configs(work,out,tools)
    (out/'README.txt').write_text(
        'Postprocessing of this FinalRuns workspace only. No sPlot/embedding/unfolding is rerun.\n'
        'Nine second-variable spectra and their RCP: z, five angularities, pTD, Nconst, lambda_0^1.\n'
        'RMS uses all planned non-nominal binning variations, with no extra stability/endpoint cuts.\n'
        'Iterations: 3 and 5 versus nominal 4, read from the exported iteration ROOT file.\n'
        'JetsReco/PriorShape shifts are relative to their own nominal control; percentages are applied to the common nominal.\n'
        'control_vs_nominal.tsv records the difference between these controls and the common nominal.\n'
        'Barlow mode/action are inherited from the snapshotted combiner config and applied only to JetsReco.\n'
        'Paired efficiency, DCA and nHitsFit variations use max_abs, not quadrature of the pair.\n'
        'Independent sources are combined with the existing combiner settings; inspect combiner_config.json.\n'
        'TEST_ONLY filenames indicate placeholder jet inputs and are not final systematic results.\n'
        'No extra Ncoll/branching-ratio normalization uncertainty is added by this adapter.\n'
        'NominalUnfolding in the final ROOT preserves nominal histograms and CovStat matrices under original names.\n'
        'Systematic covariance between bins/observables is not inferred.\n')
    comb['root_command']=args.root; dump(out/'combiner_config.json',comb)
    if args.prepare_only: print('Prepared: '+str(out)); return
    builder=module(tools[TOOLS[0]],'pipeline_components_builder')
    build_tables(builder,cfg,controls,counts,out)
    subprocess.run([sys.executable,str(tools[TOOLS[1]]),'--input',str(out/'components.tsv'),
                    '--output-tsv',str(out/'components_wide.tsv'),'--output-csv',str(out/'components_wide.csv')],check=True,cwd=str(work))
    subprocess.run([sys.executable,str(tools[TOOLS[2]]),'--config',str(out/'combiner_config.json'),'--force-root'],check=True,cwd=str(work))
    preserve_nominal(work,out,cfg,comb,args.root)
    print('SYSTEMATICS_COMPLETE: '+comb['output_root'])


if __name__=='__main__':
    try: main()
    except Exception as e:
        print('ERROR: '+str(e),file=sys.stderr); sys.exit(1)
