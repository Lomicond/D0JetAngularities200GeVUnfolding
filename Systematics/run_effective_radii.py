#!/usr/bin/env python3
"""Postprocess completed run_final outputs. No sPlot, response or unfolding rerun.
Requires numpy, uproot, matplotlib (same environment as the final combiner).
See Tests/README_effective_radii.md for assumptions and output conventions.
"""
import argparse
import copy
import csv
import hashlib
import importlib.util
import itertools
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
import uproot

# alpha, Machine Lambda index, combined label, MC branch
OBS = [(0.,8,'l10','mcJetLambda1_0'),(.5,5,'l051','mcJetLambda1_0_5'),
       (1.,1,'l11','mcJetLambda1_1'),(1.5,2,'l15','mcJetLambda1_1_5'),
       (2.,3,'l21','mcJetLambda1_2'),(3.,4,'l31','mcJetLambda1_3')]
MODES = ('center','linear','exponential')
CENTS = ('0-10%','10-40%','40-80%')
VERSION = 1


def load_json(path):
    return json.loads(Path(path).read_text())


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n')


def write_table(path, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with Path(path).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=keys, delimiter='\t')
        writer.writeheader(); writer.writerows(rows)


def read_table(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def fingerprint(path):
    p = Path(path).resolve(); s = p.stat()
    return [str(p), s.st_size, s.st_mtime_ns]


def cpp_literal(path, name):
    text = Path(path).read_text()
    text = re.sub(r'"(?:\\.|[^"\\])*"|/\*[\s\S]*?\*/|//[^\n]*',
                  lambda m: m.group() if m.group().startswith('"') else ' ', text)
    found = re.findall(r'\b'+re.escape(name)+r'\s*=\s*"([^"\n]+)"', text)
    if len(found) != 1: raise RuntimeError('Expected one literal '+name+' in '+str(path))
    return found[0]


def minmod(a, b):
    return math.copysign(min(abs(a), abs(b)), a) if a*b > 0 else 0.


def exp_shift(t):
    a = abs(t)
    if a < 1.e-3: return t/12.-t**3/720.+t**5/30240.
    return math.copysign(.5-1./a+(0. if a>50 else 1./math.expm1(a)), t)


def representatives(y, edges, alpha, mode):
    """Local minmod slopes, matching LocalAngularityCentroids.C.
    Protected atom at zero (positive alpha), or unity (alpha zero).
    No slope is estimated across that atom. Signed/nonpositive bins use center.
    """
    widths = np.diff(edges); centers = (edges[:-1]+edges[1:])/2
    x = centers.copy(); point = 1. if alpha == 0 else 0.
    protected = (edges[:-1]<=point) & (edges[1:]>point) & (widths<=.001000001)
    x[protected] = point
    flags = ['point_bin' if p else 'center' for p in protected]
    if mode == 'center': return x, flags
    for i in range(len(y)):
        if protected[i]: continue
        if y[i] <= 0:
            flags[i] = 'nonpositive_midpoint'; continue
        left = i-1 if i>0 and not protected[i-1] else i
        right = i+1 if i+1<len(y) and not protected[i+1] else i
        if left == right or y[left]<=0 or y[right]<=0:
            flags[i] = 'no_positive_neighbor_midpoint'; continue
        values = np.log(np.maximum(y, np.finfo(float).tiny)) if mode=='exponential' else y
        def slope(a,b): return (values[b]-values[a])/(centers[b]-centers[a])
        if left==i or right==i:
            s = slope(left,right); flags[i] = 'one_sided'
        else:
            s = minmod(slope(left,i),slope(i,right)); flags[i] = 'minmod'
        if mode=='linear':
            limited = np.clip(s,-2*y[i]/widths[i],2*y[i]/widths[i])
            if limited != s: flags[i] += '_limited'
            x[i] += limited/y[i]*widths[i]**2/12.
        else:
            x[i] += widths[i]*exp_shift(s*widths[i])
    return x, flags


def mean_value(y, edges, alpha, mode):
    weights = y*np.diff(edges); total = weights.sum()
    if not np.isfinite(total) or total<=0: raise ValueError('Nonpositive integrated yield')
    x,_ = representatives(y,edges,alpha,mode)
    return float(weights@x/total)


def mean_result(y, edges, cov, alpha, mode, error_mode='total_jacobian'):
    mu = mean_value(y,edges,alpha,mode)
    if mu<=0: raise ValueError('Nonpositive angularity mean')
    widths = np.diff(edges); total = float(y@widths)
    x, flags = representatives(y,edges,alpha,mode)
    fixed_grad = widths*(x-mu)/total
    grad = fixed_grad.copy()
    if mode!='center' and error_mode=='total_jacobian':
        # Differentiate the complete estimator, including the estimated slopes.
        # Piecewise minmod/positivity rules are nonsmooth: this is a local delta-method error.
        for i in range(len(y)):
            h = max(abs(y[i]), math.sqrt(max(0.,cov[i,i])), max(abs(y))*1e-8)*1e-5
            yp=y.copy(); ym=y.copy(); yp[i]+=h; ym[i]-=h
            grad[i]=(mean_value(yp,edges,alpha,mode)-mean_value(ym,edges,alpha,mode))/(2*h)
    v = float(grad@cov@grad)
    scale = float(abs(grad)@abs(cov)@abs(grad))
    if v < -1e-9*max(scale,1e-300): raise ValueError('Negative propagated variance')
    return dict(value=mu, stat=math.sqrt(max(v,0.)), yield_value=total,
                stat_fixed_centroids=math.sqrt(max(float(fixed_grad@cov@fixed_grad),0.)),
                x=x, flags=flags, gradient=grad)


def radius(a,b,alpha,beta,rho,rjet):
    power=1./(alpha-beta); value=rjet*(a['value']/b['value'])**power
    ra=a['stat']/a['value']; rb=b['stat']/b['value']
    q=ra*ra+rb*rb-2*rho*ra*rb
    if q < -1e-10*max(ra*ra+rb*rb,1e-300): raise ValueError('Negative radius variance')
    return dict(value=value,stat=abs(value*power)*math.sqrt(max(0.,q)),
                stat_rho0=abs(value*power)*math.hypot(ra,rb),rho=rho)


class Spectra:
    def __init__(self, mode_error):
        self.arrays={}; self.means={}; self.mode_error=mode_error; self.inputs=set()

    def get(self,file,obs,cent,mode,iteration=4):
        key=(str(file),obs[1],cent,iteration)
        self.inputs.add(str(file))
        if key not in self.arrays:
            name='Lambda%d_%d_it%d_ICS'%(obs[1],cent,iteration-1)
            with uproot.open(file) as f:
                prefix='' if name in f else 'NominalUnfolding/'
                h=f[prefix+name]; ch=f[prefix+'CovStat_'+name]
                y=np.asarray(h.values(),dtype=float); edges=h.axis().edges()
                cov=np.asarray(ch.values(),dtype=float)
                if cov.shape!=(len(y),len(y)): raise ValueError('Wrong covariance shape '+name)
                if any(not np.allclose(ax.edges(),edges,rtol=0,atol=1e-10) for ax in ch.axes):
                    raise ValueError('Covariance axis mismatch '+name)
                if not all(np.isfinite(v).all() for v in (y,edges,cov)) or np.any(np.diff(edges)<=0):
                    raise ValueError('Nonfinite spectrum/covariance '+name)
                scale=max(abs(cov).max(),1e-300)
                if not np.allclose(cov,cov.T,rtol=1e-7,atol=scale*1e-10):
                    raise ValueError('Asymmetric covariance '+name)
                cov=(cov+cov.T)/2
                if np.linalg.eigvalsh(cov).min() < -scale*1e-7:
                    raise ValueError('Non-PSD covariance '+name)
                self.arrays[key]=(y,edges,cov)
        mk=key+(mode,)
        if mk not in self.means:
            self.means[mk]=mean_result(*self.arrays[key],obs[0],mode,self.mode_error)
        return self.means[mk]


def mc_correlations(mc, selection, obs, config, destination):
    """Pooled true-level correlation proxy. Optional weights use squared-weight
    influence covariance for sample means, not Cov_jet / N_eff in general.
    Events are assumed independent rows (same limitation as original macro).
    """
    signature=dict(version=VERSION,input=fingerprint(mc),d0=selection,
                   branches=[o[3] for o in obs],config=config)
    if destination.exists():
        old=load_json(destination)
        if old.get('signature')==signature and not old.get('zero_variance_alpha'):
            print('[effective radii] Reusing MC correlations',flush=True)
            return np.array(old['rho_mean_proxy']),old
    print('[effective radii] Reading MC: '+str(mc),flush=True)
    branches=['mcJetPt','mcJetEta','mcD0Pt']+[o[3] for o in obs]
    wb=config.get('mc_weight_branch'); yb=config.get('mc_rapidity_branch')
    if wb: branches.append(wb)
    if yb: branches.append(yb)
    n=0; rejected=0; sw=0.; sw2=0.; first=np.zeros(len(obs)); second=np.zeros((len(obs),len(obs)))
    first2=first.copy(); second2=second.copy()
    with uproot.open(mc) as f:
        tree=f[config['mc_tree']]
        for block in tree.iterate(list(dict.fromkeys(branches)), step_size=config['mc_step_size'],library='np'):
            pt=block['mcJetPt']; dp=block['mcD0Pt']; eta=block['mcJetEta']
            keep=(pt>=config['mc_jet_pt'][0])&(pt<config['mc_jet_pt'][1])&(abs(eta)<config['mc_eta_max'])&(dp>=selection[0])&(dp<selection[1])
            if yb: keep &= abs(block[yb])<config['mc_rapidity_max']
            x=np.column_stack([block[o[3]][keep] for o in obs])
            w=block[wb][keep] if wb else np.ones(len(x))
            if not np.isfinite(w).all() or np.any(w<0): raise ValueError('MC weights must be finite and nonnegative')
            finite=np.isfinite(x).all(axis=1); rejected+=int((~finite).sum()); x=x[finite]; w=w[finite]
            n+=len(x); sw+=float(w.sum()); sw2+=float(w@w)
            first+=w@x; second+=(x*w[:,None]).T@x
            first2+=(w*w)@x; second2+=(x*(w*w)[:,None]).T@x
    if n<2 or sw<=0 or sw2<=0: raise ValueError('Insufficient selected MC')
    mu=first/sw
    cov=second/sw-np.outer(mu,mu)
    influence=(second2-np.outer(first2,mu)-np.outer(mu,first2)+sw2*np.outer(mu,mu))/sw**2
    def corr(c):
        s=np.sqrt(np.maximum(np.diag(c),0)); den=np.outer(s,s)
        r=np.divide(c,den,out=np.zeros_like(c),where=den>0)
        r=np.clip((r+r.T)/2,-1,1); np.fill_diagonal(r,1.)
        return r
    info=dict(signature=signature,n_selected=n,n_nonfinite_rejected=rejected,
              sumw=sw,neff=sw*sw/sw2,mean=mu.tolist(),rho_jet=corr(cov).tolist(),
              rho_mean_proxy=corr(influence).tolist(),cov_mean_mc=influence.tolist(),
              zero_variance_alpha=[obs[i][0] for i,v in enumerate(np.diag(influence)) if v<=0],
              note='Pooled true-level independent-row MC proxy; not the cross-covariance of separately unfolded data. No implicit FONLL, gRefMult or centrality weights.')
    if info['zero_variance_alpha']:
        raise ValueError('Undefined MC correlation (zero variance), alpha='+str(info['zero_variance_alpha']))
    dump(destination,info)
    print('[effective radii] Selected MC rows: '+str(n),flush=True)
    return corr(influence),info


def derived_row(label,cent,nom,ref,var,group,source,variation,mode,iteration=4):
    delta=var['value']-ref['value']
    # Mirror the existing combiner: control-relative percentage mapped to common nominal.
    relative=delta/ref['value']; factor=nom['value']/ref['value']
    return dict(job_label=label,observable=label,observable_pretty=label,hist_name=label,
        centrality=cent,centrality_label=CENTS[cent],method=mode,iteration_display=4,iteration_root=3,
        bin=1,bin_low=0,bin_high=1,source_group=group,source_name=source,
        component_type='nominal' if source=='nominal_value' else 'variation',
        variation_name=variation,variation_iteration=iteration,nominal_value=nom['value'],
        nominal_stat_abs=nom['stat'],nominal_stat_pct=100*nom['stat']/nom['value'],
        control_value=ref['value'],control_stat_abs=ref['stat'],variation_value=var['value'],
        variation_stat_abs=var['stat']*factor,diff=relative*nom['value'],
        diff_pct=relative*100,abs_pct=abs(relative)*100,direction='signed')


def import_module(path):
    spec=importlib.util.spec_from_file_location('effective_combiner',str(path))
    mod=importlib.util.module_from_spec(spec); sys.modules[spec.name]=mod; spec.loader.exec_module(mod)
    return mod


def calculate(work,out,config,mc,centroid_override=None):
    selection=load_json(work/'manifest.json')['D0_range']; tag='%d_%d'%tuple(selection)
    combined=work/('Systematics/Combined_'+tag)
    sources=load_json(combined/'components_config.json')
    controls=load_json(combined/'control_references.json')
    comb=load_json(combined/'combiner_config.json')
    run_info=load_json(combined/'run_info.json')
    mode=centroid_override or config['centroid']
    if mode not in MODES: raise ValueError('Unknown centroid mode')
    if config['second_binning_pairing']!='cartesian': raise ValueError('Only explicit independent Cartesian binning policy supported')
    if config['centroid_error'] not in ('total_jacobian','fixed'): raise ValueError('Invalid centroid_error')
    obs=[o for o in OBS if config['include_alpha_zero'] or o[0]>0]
    out.mkdir(parents=True,exist_ok=True)
    complete=out/'COMPLETE.json'
    if complete.exists(): complete.unlink()
    rho,mcinfo=mc_correlations(mc,selection,obs,config,out/'mc_correlations.json')
    store=Spectra(config['centroid_error']); nominal=sources['nominal']['file']
    methods={}; centroid_rows=[]; comparison=[]; diagnostics=[]
    pairs=[(i,j) for i in range(len(obs)) for j in range(i)]
    entities=[('mean_'+o[2],i,None) for i,o in enumerate(obs)]+[
        ('radius_'+obs[i][2]+'_'+obs[j][2],i,j) for i,j in pairs]
    source_groups=[(g,nominal) for g in sources['groups']]+[(c['group'],c['reference']) for c in controls.values()]
    for method in MODES:
        rows=[]
        for cent in range(3):
            def value(file,i,j=None,iteration=4):
                a=store.get(file,obs[i],cent,method,iteration)
                return a if j is None else radius(a,store.get(file,obs[j],cent,method,iteration),obs[i][0],obs[j][0],rho[i,j],config['jet_radius'])
            noms={label:value(nominal,i,j) for label,i,j in entities}
            for i,o in enumerate(obs):
                m=value(nominal,i); y,e,c=store.arrays[(str(nominal),o[1],cent,4)]
                for k in range(len(y)):
                    centroid_rows.append(dict(mode=method,centrality=cent,alpha=o[0],bin=k+1,low=e[k],high=e[k+1],density=y[k],bin_yield=y[k]*(e[k+1]-e[k]),x=m['x'][k],flag=m['flags'][k]))
            for label,i,j in entities:
                nom=noms[label]
                comparison.append(dict(mode=method,centrality=cent,observable=label,value=nom['value'],stat=nom['stat'],stat_rho0=nom.get('stat_rho0',nom['stat']),stat_fixed_centroids=nom.get('stat_fixed_centroids',''),rho=nom.get('rho','')))
                rows.append(derived_row(label,cent,nom,nom,nom,'Nominal','nominal_value','nominal',method))
                for group,reference in source_groups:
                    ref=value(reference,i,j)
                    diagnostics.append(dict(mode=method,centrality=cent,observable=label,group=group['source_group'],control=reference,control_value=ref['value'],common_nominal=nom['value'],relative_control_shift=ref['value']/nom['value']-1))
                    for v in group['variations']:
                        var=value(v['file'],i,j,int(v.get('iteration',4)))
                        row=derived_row(label,cent,nom,ref,var,group['source_group'],v['source_name'],v['variation_name'],method,int(v.get('iteration',4)))
                        # Barlow uses uncertainty of the corresponding control, not common nominal.
                        row['nominal_stat_abs']=ref['stat']*nom['value']/ref['value']
                        row['variation_code']=v.get('variation_code','')
                        rows.append(row)
                for bs in sources['binning']['sources']:
                    def scan(k):
                        folder=Path(bs['scan_dir_map'][obs[k][2]])
                        ids=[r['run_id'] for r in read_table(folder/'summary.tsv')]
                        if not ids or len(ids)!=len(set(ids)): raise ValueError('Empty/duplicate scan '+str(folder))
                        return [(rid,folder/'Output'/('OutputSpectra'+rid+'.root')) for rid in ids]
                    sa=scan(i)
                    if j is None:
                        variants=[(rid,value(f,i)) for rid,f in sa]
                    elif bs['source_name']=='binning_first_variable':
                        sb=dict(scan(j))
                        if set(sb)!=set(r for r,_ in sa): raise ValueError('Unmatched jet pT scan IDs')
                        variants=[]
                        for rid,fa in sa:
                            va=store.get(fa,obs[i],cent,method); vb=store.get(sb[rid],obs[j],cent,method)
                            variants.append((rid,radius(va,vb,obs[i][0],obs[j][0],rho[i,j],config['jet_radius'])))
                    else:
                        # Independent reco binning choices: every pair, each once; no nominal in RMS.
                        variants=[]
                        for (ra,fa),(rb,fb) in itertools.product(sa,scan(j)):
                            va=store.get(fa,obs[i],cent,method); vb=store.get(fb,obs[j],cent,method)
                            variants.append((ra+'__'+rb,radius(va,vb,obs[i][0],obs[j][0],rho[i,j],config['jet_radius'])))
                    for rid,var in variants:
                        rows.append(derived_row(label,cent,nom,nom,var,'Binning',bs['source_name'],rid,method))
        methods[method]=rows
    write_table(out/'centroids.tsv',centroid_rows)
    write_table(out/'centroid_comparison.tsv',comparison)
    write_table(out/'control_comparison.tsv',diagnostics)
    index=load_json(combined/'tools/index.json')
    combiner=import_module(combined/'tools'/index['systematics_final_combiner_v*.py'])
    all_results=[]; all_details=[]
    for method,rows in methods.items():
        path=out/('components_'+method+'.tsv'); write_table(path,rows)
        cfg=copy.deepcopy(comb); cfg['input']=str(path); cfg['project_dir']=str(work)
        cfg['total']['include_stat']=False
        for g in cfg['groups']:
            if g.get('select',{}).get('source_group')=='Binning':
                # Here entries are actual derived-observable shifts, not preaggregated bin errors.
                g['combine_variations']='rms'
        dump(out/('combiner_'+method+'.json'),cfg)
        results,details,names=combiner.build_final_table(cfg)
        for r in results:
            for name in cfg['total'].get('include_groups',names):
                if int(r.get(combiner.safe_name(name)+'_n',0))==0:
                    raise ValueError('Missing systematic group '+name+' for '+r['job_label'])
            for k in ('nominal_value','stat_abs','total_syst_sym_abs'):
                if not math.isfinite(float(r[k])): raise ValueError('Nonfinite result '+str(r))
            r['selected']=method==mode; r['mode']=method; r['test_only']=run_info['test_only']
        all_results+=results; all_details+=details
    write_table(out/'all_results.tsv',all_results)
    write_table(out/'barlow_details.tsv',all_details)
    selected=[r for r in all_results if r['mode']==mode]
    write_table(out/'angularity_means.tsv',[r for r in selected if r['job_label'].startswith('mean_')])
    write_table(out/'effective_radii.tsv',[r for r in selected if r['job_label'].startswith('radius_')])
    metadata=dict(version=VERSION,run=str(work),D0_range=selection,config=config,selected_centroid=mode,
        test_only=run_info['test_only'],alphas=[o[0] for o in obs],n_pairs=len(pairs),
        mc=fingerprint(mc),mc_pooling='all selected centralities, same proxy for each data centrality',
        statistical_error='Within-observable full CovStat, between-observable true-MC rho approximation. MC-rho uncertainty not propagated. Independent MC rows assumed.',
        centroid_error='total_jacobian: numerical local derivative including centroid dependence; fixed: conditional derivative only. Nonsmooth limiters are not a full toy propagation.',
        systematics='Recompute means/radii per variation; same-run physical variations paired; second-variable binning Cartesian independent choices; RMS excludes nominal; original combination/Barlow rules reused for derived observables.',
        centroid_systematic='Three estimators compared, NOT added as an extra uncertainty source.',
        bins='All regular bins including last; no flow. Narrow zero/unity point retained at exact point. Signed bin yields retained.',
        input_spectra=[fingerprint(p) for p in sorted(store.inputs)])
    dump(out/'metadata.json',metadata)
    # Tables as TTrees, plus conventional covariance/correlation TH2 for ROOT readers.
    with uproot.recreate(out/'effective_radii.root') as f:
        f['metadata']=json.dumps(metadata)
        f['mc_rho']=(rho,np.arange(len(obs)+1,dtype=float),np.arange(len(obs)+1,dtype=float))
        for method in MODES:
            for cent in range(3):
                errors=np.array([store.get(nominal,o,cent,method)['stat'] for o in obs])
                f[method+'/CovStatMeans_cent%d'%cent]=(rho*np.outer(errors,errors),np.arange(len(obs)+1,dtype=float),np.arange(len(obs)+1,dtype=float))
            rs=[r for r in all_results if r['mode']==method]
            for kind in ('mean','radius'):
                subset=[r for r in rs if r['job_label'].startswith(kind+'_')]
                tree=f.mktree(method+'/'+kind,{'observable':'string','centrality':'int32','value':'float64','stat':'float64','syst_down':'float64','syst_up':'float64','syst_sym':'float64'})
                tree.extend({'observable':[r['job_label'] for r in subset],
                    'centrality':np.array([int(r['centrality']) for r in subset],dtype=np.int32),
                    **{target:np.array([float(r[source]) for r in subset]) for target,source in (
                        ('value','nominal_value'),('stat','stat_abs'),('syst_down','total_syst_down_abs'),('syst_up','total_syst_up_abs'),('syst_sym','total_syst_sym_abs'))}})
    plot(out,selected,comparison,rho,obs,metadata)
    dump(complete,dict(version=VERSION,selected_centroid=mode,test_only=run_info['test_only'],
                       outputs={p.name:fingerprint(p)[1:] for p in out.iterdir() if p.suffix in ('.root','.tsv','.pdf','.json','.png') and p.name!='COMPLETE.json'}))
    print('EFFECTIVE_RADII_OK: '+str(out),flush=True)


def plot(out,selected,comparison,rho,obs,metadata):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    alpha_by_name = {o[2]: o[0] for o in obs}
    def exponents(label):
        kind = 'radius_' if label.startswith('radius_') else 'mean_'
        return tuple(alpha_by_name[name] for name in label[len(kind):].split('_'))
    def pair_label(label):
        return '(' + ', '.join('%g' % a for a in exponents(label)) + ')'
    all_rows = read_table(out/'all_results.tsv')
    with PdfPages(out/'effective_radii.pdf') as pdf:
        fig,ax=plt.subplots(figsize=(7,6)); im=ax.imshow(rho,vmin=-1,vmax=1,cmap='coolwarm')
        ax.set_xticks(range(len(obs)),[str(o[0]) for o in obs]); ax.set_yticks(range(len(obs)),[str(o[0]) for o in obs])
        ax.set(xlabel='alpha',ylabel='alpha',title='MC correlation proxy (pooled true jets)')
        fig.colorbar(im,ax=ax); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
        for kind in ('mean_','radius_'):
            labels=list(dict.fromkeys(r['job_label'] for r in selected if r['job_label'].startswith(kind)))
            labels.sort(key=exponents)
            fig,axes=plt.subplots(3,1,figsize=(max(10,len(labels)*.7),10),sharex=True)
            for c,ax in enumerate(axes):
                rs={r['job_label']:r for r in selected if int(r['centrality'])==c}
                x=np.arange(len(labels)); y=np.array([float(rs[l]['nominal_value']) for l in labels])
                stat=np.array([float(rs[l]['stat_abs']) for l in labels])
                syst=np.array([float(rs[l]['total_syst_sym_abs']) for l in labels])
                ax.errorbar(x,y,yerr=syst,fmt='none',ecolor='lightsteelblue',elinewidth=8,label='systematic')
                ax.errorbar(x,y,yerr=stat,fmt='o',color='black',capsize=3,label='statistical (MC rho proxy)')
                for k,m in enumerate(MODES):
                    vals={r['observable']:r['value'] for r in comparison if r['mode']==m and r['centrality']==c}
                    ax.plot(x+(k-1)*.12,[vals[l] for l in labels],'.',label=m)
                ax.set_title(CENTS[c]); ax.grid(alpha=.2); ax.set_ylabel('mean' if kind=='mean_' else 'effective radius')
            axes[0].legend(ncol=3,fontsize=8)
            ticks = [pair_label(l) if kind=='radius_' else '%g' % exponents(l)[0] for l in labels]
            axes[-1].set_xticks(range(len(labels)), ticks)
            axes[-1].set_xlabel(r'$(\alpha,\beta)$' if kind=='radius_' else r'$\alpha$', fontsize=14)
            for ax in axes:
                ax.set_ylabel(r'$R_{\mathrm{eff}}^{(\alpha,\beta)}$' if kind=='radius_' else r'$\langle\lambda_\alpha^1\rangle$', fontsize=14)
            fig.suptitle(('TEST ONLY — ' if metadata['test_only'] else '')+'D0 %d–%d; selected %s'%(*metadata['D0_range'],metadata['selected_centroid']))
            fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

        # Focused centrality comparison. Only the selected method carries error bars;
        # other centroid estimators are small horizontally offset points.
        focused = ['radius_l11_l051', 'radius_l15_l051']
        lookup = {(r['job_label'], int(r['centrality']), r['mode']): r for r in all_rows}
        chosen = metadata['selected_centroid']
        colors = {'center':'#343434','linear':'#0072B2','exponential':'#D55E00'}
        markers = {'center':'o','linear':'s','exponential':'^'}
        fig, axes = plt.subplots(1,2,figsize=(11.7,5.6),sharey=True)
        for ax, label in zip(axes,focused):
            rows = [lookup[(label,c,chosen)] for c in range(3)]
            x = np.arange(3)
            y = np.array([float(r['nominal_value']) for r in rows])
            stat = np.array([float(r['stat_abs']) for r in rows])
            syst = np.array([float(r['total_syst_sym_abs']) for r in rows])
            ax.errorbar(x,y,yerr=syst,fmt='none',ecolor='#becddd',elinewidth=10,
                        alpha=.65,label='Systematic (sym.)',zorder=1)
            ax.errorbar(x,y,yerr=stat,fmt=markers[chosen],color=colors[chosen],
                        markersize=7,capsize=4,elinewidth=1.4,
                        label=chosen.capitalize()+' (selected), stat.',zorder=4)
            others = [m for m in MODES if m!=chosen]
            for offset, method in zip((-.15,.15),others):
                values = [float(lookup[(label,c,method)]['nominal_value']) for c in range(3)]
                ax.plot(x+offset,values,linestyle='none',marker=markers[method],
                        markersize=4,color=colors[method],label=method.capitalize()+' (values only)',zorder=5)
            ax.set_xticks(x,CENTS); ax.set_xlim(-.45,2.45)
            ax.set_xlabel('Centrality',fontsize=12)
            ax.set_title(r'$(\alpha,\beta) = $'+pair_label(label),fontsize=14)
            ax.grid(axis='y',alpha=.25)
        axes[0].set_ylabel(r'$R_{\mathrm{eff}}^{(\alpha,\beta)}$',fontsize=15)
        axes[0].legend(fontsize=9,loc='best')
        title = ('TEST ONLY — ' if metadata['test_only'] else '')+'D0 %d–%d GeV/c'%tuple(metadata['D0_range'])
        fig.suptitle(title,fontsize=15)
        fig.text(.5,.015,'Small side points: centroid comparison, not additional systematic errors.',ha='center',fontsize=9)
        fig.tight_layout(rect=(0,.04,1,.95)); pdf.savefig(fig)
        fig.savefig(out/'effective_radii_centrality.pdf')
        fig.savefig(out/'effective_radii_centrality.png',dpi=180)
        plt.close(fig)

        # Three rows per exponent pair, columns for the three centralities.
        # Split long tables across pages instead of shrinking the numbers.
        labels = sorted({r['job_label'] for r in all_rows if r['job_label'].startswith('radius_')},key=exponents)
        table_rows = []
        for label in labels:
            for method in MODES:
                for cent in range(3):
                    row = lookup[(label,cent,method)]
                    table_rows.append(dict(alpha=exponents(label)[0],beta=exponents(label)[1],
                        centrality=CENTS[cent],centroid=method,value=float(row['nominal_value']),
                        stat=float(row['stat_abs']),syst_sym=float(row['total_syst_sym_abs']),
                        syst_down=float(row['total_syst_down_abs']),syst_up=float(row['total_syst_up_abs'])))
        write_table(out/'effective_radii_table.tsv',table_rows)
        def number_cell(row):
            value,stat,syst = (float(row[k]) for k in ('nominal_value','stat_abs','total_syst_sym_abs'))
            nonzero = [e for e in (stat,syst) if e>0]
            digits = min(7,max(4,1-int(math.floor(math.log10(min(nonzero)))))) if nonzero else 4
            if nonzero and min(nonzero)<1e-7:
                return '%.5g ± %.2g ± %.2g' % (value,stat,syst)
            return ('{0:.{d}f} ± {1:.{d}f} ± {2:.{d}f}').format(value,stat,syst,d=digits)
        with PdfPages(out/'effective_radii_tables.pdf') as tables_pdf:
            for start in range(0,len(labels),5):
                subset = labels[start:start+5]; cells=[]
                for label in subset:
                    for mi,method in enumerate(MODES):
                        cells.append([pair_label(label) if mi==0 else '', method.capitalize()]+
                                     [number_cell(lookup[(label,c,method)]) for c in range(3)])
                fig,ax=plt.subplots(figsize=(13,8.3));ax.axis('off')
                ax.set_title(title+'\nEffective radii: value ± statistical ± systematic (sym.)',fontsize=14,pad=20)
                table=ax.table(cellText=cells,colLabels=[r'$(\alpha,\beta)$','Centroid']+list(CENTS),
                               cellLoc='center',colWidths=[.09,.12,.263,.263,.263],bbox=[0,.10,1,.84])
                table.auto_set_font_size(False);table.set_fontsize(9)
                for (r,c),cell in table.get_celld().items():
                    cell.set_edgecolor('#d0d5da');cell.set_linewidth(.5)
                    if r==0:
                        cell.set_facecolor('#dbe6f0');cell.set_text_props(weight='bold')
                    else:
                        cell.set_facecolor('#f1f5f8' if ((r-1)//3)%2==0 else 'white')
                ax.text(.5,.05,'All regular bins included. Stat.: full within-observable covariance + MC correlation proxy.',
                        ha='center',transform=ax.transAxes,fontsize=9)
                ax.text(.5,.015,'Centroid choice is not an extra systematic source. Pairs %d–%d of %d.' % (start+1,start+len(subset),len(labels)),
                        ha='center',transform=ax.transAxes,fontsize=9)
                fig.tight_layout();pdf.savefig(fig);tables_pdf.savefig(fig);plt.close(fig)


def replot(out):
    """Plot saved numerical results only; no MC or systematic recomputation."""
    metadata=load_json(out/'metadata.json')
    all_rows=read_table(out/'all_results.tsv')
    selected=[r for r in all_rows if r['mode']==metadata['selected_centroid']]
    comparison=read_table(out/'centroid_comparison.tsv')
    for r in comparison:
        r['centrality']=int(r['centrality']);r['value']=float(r['value'])
    obs=[o for o in OBS if o[0] in metadata['alphas']]
    mc=load_json(out/'mc_correlations.json')
    marker=out/'COMPLETE.json'
    completed=marker.exists()
    if completed: marker.unlink()
    plot(out,selected,comparison,np.array(mc['rho_mean_proxy']),obs,metadata)
    if completed:
        dump(marker,dict(version=metadata['version'],selected_centroid=metadata['selected_centroid'],
            test_only=metadata['test_only'],outputs={p.name:fingerprint(p)[1:] for p in out.iterdir()
            if p.suffix in ('.root','.tsv','.pdf','.json','.png') and p.name!='COMPLETE.json'}))
    print('PLOTS_ONLY_OK: '+str(out),flush=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--run',type=Path,required=True)
    ap.add_argument('--config',type=Path,default=Path(__file__).with_name('effective_radii_config.json'))
    ap.add_argument('--centroid',choices=MODES)
    ap.add_argument('--plots-only',action='store_true',help='Redraw saved results; do not read MC or recompute errors')
    ap.add_argument('--mc',type=Path,help='Override MC input; otherwise read saved config.h')
    ap.add_argument('--output-dir',type=Path)
    a=ap.parse_args(); work=a.run.resolve()
    tag='%d_%d'%tuple(load_json(work/'manifest.json')['D0_range'])
    out=(a.output_dir or work/('Systematics/EffectiveRadius_'+tag)).resolve()
    if a.plots_only:
        if a.centroid or a.mc: raise ValueError('--plots-only uses the saved centroid/MC selection; omit --centroid and --mc')
        replot(out)
        return
    config=load_json(a.config)
    mc=a.mc or Path(cpp_literal(work/'config.h','McJetsFileData'))
    if not mc.is_absolute(): mc=work/mc
    calculate(work,out,config,mc.resolve(),a.centroid)



if __name__=='__main__':
    try: main()
    except Exception as exc:
        print('ERROR: effective radii: '+str(exc),file=sys.stderr)
        sys.exit(1)
