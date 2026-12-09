#!/usr/bin/env bash
# Run from the directory containing config.h. Python >= 3.6 and ROOT required.
# Usage: bash Systematics/Binning/02_BinningObservables.sh 1 10 all [--dry-run]
# New selectors: nconst (index 6), l10 (lambda_0^1, index 7).
# Nconst: preserve unit bins, shift wider-bin boundaries by +/-1.
# l10: shift by +/-0.025 (width-limited), preserve narrow unity bin and endpoints.
set -euo pipefail
python3 - "$@" <<'PY'
import argparse, ast, csv, hashlib, json, re, shutil, subprocess, sys
from pathlib import Path

SETTINGS = {
 'z': ('Z', -1, .025), 'l11': ('L11',0,.005),
 'l11p5': ('L11p5',1,.0025), 'l12': ('L12',2,.0025),
 'l13': ('L13',3,.00125), 'l10p5': ('L10p5',4,.01), 'ptd': ('PTD',5,.025),
 'nconst': ('Nconst',6,1.0), 'l10': ('L10',7,.025)}
p=argparse.ArgumentParser(description='Separate reco-binning scans for z, angularities, pTD, Nconst and lambda_0^1.')
p.add_argument('minimum',type=int,choices=[1,5]); p.add_argument('maximum',type=int,choices=[10])
p.add_argument('observable',choices=['all']+list(SETTINGS))
p.add_argument('--dry-run',action='store_true',help='Generate plans and overrides; do not run ROOT.')
p.add_argument('--output-base',default='Systematics/Binning')
p.add_argument('--cache-prefix',default='./Output/CacheRM')
a=p.parse_args(); project=Path.cwd()
for f in ['config.h','config_hist.h','Unfolding/Machine.C']:
 if not Path(f).is_file(): sys.exit('Missing '+f+'; run from project directory.')
# Preserve string literals while removing C++ comments.
src=Path('config.h').read_text()
clean=re.sub(r'"(?:\\.|[^"\\])*"|/\*[\s\S]*?\*/|//[^\n]*',
             lambda m: m.group(0) if m.group(0).startswith('"') else ' ',src)
def array(name):
 matches=list(re.finditer(r'\b'+re.escape(name)+r'\s*(?:\[[^\]]*\]\s*)+\s*=\s*\{',clean))
 if len(matches)!=1: raise RuntimeError('Expected one literal initializer for '+name)
 start=matches[0].end()-1; depth=0
 for end in range(start,len(clean)):
  if clean[end]=='{': depth+=1
  elif clean[end]=='}':
   depth-=1
   if depth==0: break
 text=clean[start:end+1]
 if not re.fullmatch(r'[\s{},+\-\d.eE]+',text):
  raise RuntimeError('Non-literal binning in '+name+'; expressions need explicit support.')
 result=ast.literal_eval(text.replace('{','[').replace('}',']'))
 if len(result)!=3: raise RuntimeError('Expected three centralities: '+name)
 return result
ptreco=array('ptRecoBinsVec'); pttrue=array('ptMcBinsVecCustom')
if a.minimum==5:
 ptreco=[[5]+[x for x in r if x>5] for r in ptreco]
 pttrue=[[5]+[x for x in r if x>5] for r in pttrue]
angreco=array('angRecoBinsVec'); angtrue=array('angMcBinsVecCustom')
zreco=array('zRecoBinsVec'); ztrue=array('zMcBinsVecCustom')
def fmt(xs): return ', '.join('%.12g'%x for x in xs)
def valid(xs): return len(xs)>1 and all(y>x for x,y in zip(xs,xs[1:]))
def assign(target,edges,tag):
 return 'double '+tag+'[]={'+fmt(edges)+'};\n'+target+'.assign('+tag+', '+tag+' + '+str(len(edges))+');\n'
def override(name,rs):
 idx=SETTINGS[name][1]
 s='{\nUseCachedRM=true; FillStandardRM=false; FillCacheRM=false;\nClosureTest=false; crossClosure=false;\nuseCustomPtRecoBins=true;\nCacheRMFileName='+json.dumps(a.cache_prefix)+';\n'
 for c in range(3):
  s+=assign('ptRecoBinsVec[%d]'%c,ptreco[c],'pr%d'%c)
  s+=assign('ptMcBinsVecCustom[%d]'%c,pttrue[c],'pt%d'%c)
  target='zRecoBinsVec[%d]'%c if idx<0 else 'angRecoBinsVec[%d][%d]'%(c,idx)
  s+=assign(target,rs[c],'obs%d'%c)
 return s+'}\n'
def tsv(path,header,rows):
 with path.open('w') as f:
  w=csv.writer(f,delimiter='\t'); w.writerow(header); w.writerows(rows)
# Legacy summary columns: retain spelling/order for downstream readers.
HEADERS = {'z': ['run_id', 'z_true_start', 'z_true_n_bins', 'z_reco_start', 'z_reco_n_bins', 'z_nudge_mode', 'z_reco_edges', 'z_true_edges', 'override_file', 'root_log'], 'l11': ['run_id', 'l11_edge_shift', 'l11_reco_max', 'l11_dense_bins', 'l11_reco_n_bins', 'l11_true_max', 'l11_true_n_bins', 'l11_reco_edges', 'l11_true_edges', 'override_file', 'root_log'], 'l11p5': ['run_id', 'l11p5_edge_shift', 'l11p5_reco_max', 'l11p5_dense_bins', 'l11p5_reco_n_bins', 'l11p5_true_max', 'l11p5_true_n_bins', 'l11p5_reco_edges', 'l11p5_true_edges', 'override_file', 'root_log'], 'l12': ['run_id', 'l12_edge_shift', 'l12_reco_max', 'l12_dense_bins', 'l12_reco_n_bins', 'l12_true_max', 'l12_true_n_bins', 'l12_reco_edges', 'l12_true_edges', 'override_file', 'root_log'], 'l13': ['run_id', 'l13_edge_shift', 'l13_reco_max', 'l13_dense_bins', 'l13_reco_n_bins', 'l13_true_max', 'l13_true_n_bins', 'l13_reco_edges', 'l13_true_edges', 'override_file', 'root_log'], 'l10p5': ['run_id', 'l10p5_edge_shift', 'l10p5_reco_max', 'l10p5_dense_bins', 'l10p5_reco_n_bins', 'l10p5_true_max', 'l10p5_true_n_bins', 'l10p5_reco_edges', 'l10p5_true_edges', 'override_file', 'root_log'], 'ptd': ['run_id', 'pTD_edge_shift', 'pTD_true_start', 'pTD_true_n_bins', 'pTD_reco_start', 'pTD_reco_n_bins', 'pTD_reco_edges', 'pTD_true_edges', 'override_file', 'root_log']}
for name in ('nconst','l10'):
 HEADERS[name]=['run_id']+[name+s for s in ('_edge_shift','_reco_start','_reco_n_bins','_true_start','_true_n_bins','_reco_edges','_true_edges')]+['override_file','root_log']
root=shutil.which('root')
if not a.dry_run and not root: sys.exit('root is not in PATH')
selected=list(SETTINGS) if a.observable=='all' else [a.observable]
scans=[]
for name in selected:
 title,idx,step=SETTINGS[name]
 if idx>=0 and any(len(r)<=idx for r in angreco+angtrue):
  sys.exit('Missing observable index %d for %s in config.h'%(idx,name))
 rs=zreco if idx<0 else [r[idx] for r in angreco]
 ts=ztrue if idx<0 else [r[idx] for r in angtrue]
 if not all(valid(r) for r in rs+ts+ptreco+pttrue): sys.exit('Invalid nominal edges: '+name)
 # Keep special point bin boundaries fixed, irrespective of their exact values.
 protected=[]
 for r in rs:
  point=1.0 if name in ('ptd','l10','nconst') else 0.0
  if name=='nconst' and any(abs(x-(round(x-.5)+.5))>1e-8 for x in r):
   sys.exit('Nconst reco edges must be half-integers in config.h.')
  fixed={0,len(r)-1}
  if name!='z':
   bins=[k for k in range(len(r)-1) if r[k]<=point<r[k+1] and (name=='ptd' or (name=='nconst' and abs(r[k+1]-r[k]-1)<1e-8) or (name not in ('ptd','nconst') and r[k+1]-r[k]<=.001))]
   if len(bins)!=1: sys.exit('Missing narrow special-point bin in '+name+'; check config.h.')
   fixed.update([bins[0],bins[0]+1])
  protected.append(fixed)
 plan=[]; seen=set(); skipped=[]
 for c,r in enumerate(rs):
  for sign in [0,-1,1]:
   e=list(r)
   for k in range(1,len(r)-1):
    if k in protected[c]: continue
    if name=='nconst':
     # Leave all unit-width bins untouched; move only shared edges of wider bins.
     if min(r[k]-r[k-1],r[k+1]-r[k])<=1+1e-8: continue
     e[k]=r[k]+sign
    else:
     gap=r[k]-r[k-1] if sign<0 else r[k+1]-r[k]
     e[k]=round(r[k]+sign*min(step,gap/2),12)
   key=tuple(e)
   if key in seen: continue
   seen.add(key)
   if not valid(e): raise RuntimeError('Invalid generated binning')
   # Same simple bin-count requirement as the original observable scans.
   if any(len(e)<len(t) for t in ts):
    skipped.append([c,sign,fmt(e),'Nreco < Ntrue']); continue
   # Do not put an exact duplicate of the full nominal setup into RMS.
   if all(e==nom for nom in rs): continue
   plan.append(dict(reference=c,direction=sign,edges=e))
 scan=(Path(a.output_base)/('scan%s_%d_%d'%(title,a.minimum,a.maximum))).resolve()
 manifest=dict(version=1,observable=name,range=[a.minimum,a.maximum],step=step,
               reco_nominal=rs,truth=ts,ptreco=ptreco,pttrue=pttrue,variants=plan,
               config_sha256=hashlib.sha256(src.encode()).hexdigest(),cache_prefix=a.cache_prefix)
 manifest_text=json.dumps(manifest,indent=2)+'\n'
 if scan.exists() and any(scan.iterdir()):
  old=scan/'observable_plan.json'
  if not old.exists() or old.read_text()!=manifest_text:
   sys.exit('Existing scan differs: '+str(scan)+'. Use --output-base for a fresh parent directory.')
  if list((scan/'Output').glob('*.root')) or (scan/'nominal/Output/OutputSpectranominal.root').exists():
   sys.exit('Results already exist: '+str(scan)+'. Use a fresh --output-base.')
 for folder in ['overrides','runs','Output','nominal/Output']:
  (scan/folder).mkdir(parents=True,exist_ok=True)
 (scan/'observable_plan.json').write_text(manifest_text)
 (scan/'overrides/nominal.C').write_text(override(name,rs))
 rows=[]
 for j,v in enumerate(plan,1):
  rid='r%06d'%j
  (scan/'overrides'/('override_'+rid+'.C')).write_text(override(name,[v['edges']]*3))
  rows.append([rid,v['reference'],v['direction'],step,fmt(v['edges'])])
 tsv(scan/'planned_combinations.tsv',['run_id','reference_centrality_index','direction','requested_shift','reco_edges'],rows)
 tsv(scan/'skipped_combinations.tsv',['reference','direction','edges','reason'],skipped)
 print('%s: nominal + %d unique variations -> %s'%(name,len(plan),scan),flush=True)
 scans.append((name,scan,rs,ts,plan))
if a.dry_run: sys.exit(0)
cache=Path(a.cache_prefix+'_%d_%d.root'%(a.minimum,a.maximum)).resolve()
for f in [cache,Path('Output/Output_ICS2.root'),Path('Output/Output_D02.root')]:
 if not f.is_file(): sys.exit('Missing input: '+str(f))
def runroot(cmd,log):
 with log.open('w') as f:
  result=subprocess.run([root,'-l','-b','-q',cmd],stdout=f,stderr=subprocess.STDOUT)
 if result.returncode: sys.exit('ROOT failed: '+str(log))
# Check actual cached axes for every planned edge before expensive runs.
for name,scan,rs,ts,plan in scans:
 idx=SETTINGS[name][1]
 s='#include <TFile.h>\n#include <THnSparse.h>\n#include <TSystem.h>\n#include <TMath.h>\n{\nTFile *f=TFile::Open('+json.dumps(str(cache))+');\nif (!f || f->IsZombie()) gSystem->Exit(1);\n'
 for c in range(3):
  key='hCacheMatchPtZ_cent%d'%c if idx<0 else 'hCacheMatchPtAng_cent%d_ang%d'%(c,idx)
  allreco=sorted(set(rs[c]+[x for v in plan for x in v['edges']]))
  s+='{ THnSparse *h=dynamic_cast<THnSparse*>(f->Get('+json.dumps(key)+')); if (!h) gSystem->Exit(1);\n'
  for axis,edges in enumerate([ptreco[c],allreco,pttrue[c],ts[c]]):
   s+='{ double edges[]={'+fmt(edges)+'}; TAxis *ax=h->GetAxis(%d);\n'%axis
   s+='for (unsigned int i=0;i<sizeof(edges)/sizeof(double);++i) { bool found=false;\n'
   s+='for(int b=1;b<=ax->GetNbins()+1;++b) if(TMath::Abs(ax->GetBinLowEdge(b)-edges[i])<1e-8) found=true;\n'
   s+='if(!found) { cout << "'+key+' axis %d missing edge " << edges[i] << endl; gSystem->Exit(1); } } }\n'%axis
  s+='}\n'
 s+='f->Close(); delete f; }\n'
 check=scan/'check_cache.C'; check.write_text(s)
 runroot(str(check),scan/'check_cache.log')
# Preserve original summary fields; detailed truth arrays are in the manifest.
compiled=False
(project/'OutputPdf').mkdir(exist_ok=True)
for name,scan,rs,ts,plan in scans:
 jobs=[('nominal',None,scan/'nominal',scan/'overrides/nominal.C')]
 jobs += [('r%06d'%j,v,scan,scan/'overrides'/('override_r%06d.C'%j)) for j,v in enumerate(plan,1)]
 for rid,v,out,ovr in jobs:
  logdir=out/'runs'/rid; logdir.mkdir(parents=True,exist_ok=True)
  macro=str(project/'Unfolding/Machine.C')+('+' if compiled else '++')
  cmd='%s(true,true,-30,4,0,%s,%d,%d,%s,%s,0,0)'%(macro,json.dumps(rid),a.minimum,a.maximum,json.dumps(str(ovr)),json.dumps(str(out)))
  (logdir/'command.json').write_text(json.dumps([root,'-l','-b','-q',cmd],indent=2))
  print('[%s/%s] %s'%(name,rid,logdir/'root.log'),flush=True)
  runroot(cmd,logdir/'root.log'); compiled=True
  output=out/'Output'/('OutputSpectra'+rid+'.root')
  if not output.is_file() or output.stat().st_size==0: sys.exit('Missing output: '+str(output))
  check=logdir/'check_output.C'
  check.write_text('{ TFile *f=TFile::Open('+json.dumps(str(output))+'); if(!f || f->IsZombie() || f->TestBit(TFile::kRecovered) || !f->GetNkeys()) gSystem->Exit(1); f->Close(); delete f; }\n')
  runroot(str(check),logdir/'check_output.log')
  if v is None: continue
  e=v['edges']; t=ts[0]; prefix='pTD' if name=='ptd' else name
  values={'run_id':rid,'override_file':str(ovr),'root_log':str(logdir/'root.log'),
   prefix+'_edge_shift':v['direction']*SETTINGS[name][2],prefix+'_reco_edges':fmt(e),prefix+'_true_edges':fmt(t),
   prefix+'_reco_n_bins':len(e)-1,prefix+'_true_n_bins':len(t)-1,
   prefix+'_reco_max':e[-1],prefix+'_true_max':t[-1],prefix+'_reco_start':e[0],prefix+'_true_start':t[0],
   prefix+'_dense_bins':sum(1 for x,y in zip(e,e[1:]) if y-x<=min(b-a for a,b in zip(rs[v['reference']][1:],rs[v['reference']][2:]))+1e-10),
   'z_nudge_mode':{0:'none',-1:'down',1:'up'}[v['direction']]}
  summary=scan/'summary.tsv'
  with summary.open('a') as f:
   w=csv.writer(f,delimiter='\t')
   if f.tell()==0: w.writerow(HEADERS[name])
   w.writerow([values[x] for x in HEADERS[name]])
 print('Finished '+name,flush=True)
print('All requested scans finished. Nominal is separate and excluded from summary.tsv/RMS.')
PY
