#!/usr/bin/env python3
"""Small mathematical + synthetic ROOT integration tests (no production files)."""
import importlib.util
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
import numpy as np
import uproot

SOURCE=Path(__file__).resolve().parents[1]/'Systematics/run_effective_radii.py'
spec=importlib.util.spec_from_file_location('radii',SOURCE)
er=importlib.util.module_from_spec(spec);spec.loader.exec_module(er)


class MathTests(unittest.TestCase):
    def setUp(self):
        self.edges=np.array([0.,.0001,.1,.25,.5,1.])
        self.y=np.array([500.,5.,4.,2.,.5])
        self.cov=np.diag((self.y*.1)**2)+np.outer(self.y,self.y)*.04

    def test_center_covariance_and_normalization(self):
        r=er.mean_result(self.y,self.edges,self.cov,1.,'center')
        w=np.diff(self.edges); x=(self.edges[:-1]+self.edges[1:])/2;x[0]=0
        mu=(self.y*w)@x/(self.y@w);g=w*(x-mu)/(self.y@w)
        self.assertAlmostEqual(r['value'],mu)
        self.assertAlmostEqual(r['stat']**2,g@self.cov@g)
        for mode in er.MODES:
            a=er.mean_result(self.y,self.edges,self.cov,1.,mode)
            b=er.mean_result(3*self.y,self.edges,9*self.cov,1.,mode)
            self.assertAlmostEqual(a['value'],b['value'],places=12)
            self.assertAlmostEqual(a['stat'],b['stat'],places=8)

    def test_local_centroids_and_point(self):
        edges=np.array([0.,1.,2.,3.]); y=np.exp(-np.array([.5,1.5,2.5]))
        x,_=er.representatives(y,edges,1.,'exponential')
        np.testing.assert_allclose(x,np.array([.5,1.5,2.5])+er.exp_shift(-1.))
        y=np.array([3.5,2.5,1.5]); x,_=er.representatives(y,edges,1.,'linear')
        np.testing.assert_allclose(x,np.array([.5,1.5,2.5])-1/y/12)
        for mode in er.MODES:
            x,_=er.representatives(self.y,self.edges,1.,mode);self.assertEqual(x[0],0.)
            x,_=er.representatives(np.array([1.,10.,1.]),np.array([0.,.9999,1.0001,1.1]),0.,mode)
            self.assertEqual(x[1],1.)

    def test_radius_error(self):
        a={'value':.1,'stat':.01};b={'value':.2,'stat':.02}
        r=er.radius(a,b,2.,1.,1.,.4)
        self.assertAlmostEqual(r['value'],.2);self.assertAlmostEqual(r['stat'],0.)
        r=er.radius(a,b,2.,1.,0.,.4)
        self.assertAlmostEqual(r['stat'],.2*np.sqrt(.02))

    def test_centroid_gradient(self):
        for mode in er.MODES:
            a=er.mean_result(self.y,self.edges,self.cov,1.,mode)
            d=np.array([.1,.2,-.1,.3,-.05]);eps=1e-5
            finite=(er.mean_value(self.y+eps*d,self.edges,1.,mode)-er.mean_value(self.y-eps*d,self.edges,1.,mode))/(2*eps)
            self.assertAlmostEqual(a['gradient']@d,finite,places=7)


class IntegrationTest(unittest.TestCase):
    @unittest.skipUnless(len(sys.argv)>1 and Path(sys.argv[-1]).is_file(), 'Pass the existing systematics_final_combiner_v10.py path to run integration')
    def test_pipeline_outputs(self):
        with tempfile.TemporaryDirectory() as td:
            work=Path(td);out=work/'effective';combined=work/'Systematics/Combined_1_10';combined.mkdir(parents=True)
            er.dump(work/'manifest.json',{'D0_range':[1,10]})
            def rootfile(name,scale=1.,shape=0.):
                file=work/name
                with uproot.recreate(file) as f:
                    for o in er.OBS:
                        edges=np.array([0.,.0001,.1,.3,.6,1.]) if o[0]>0 else np.array([0.,.4,.8,.9999,1.0001,1.02])
                        y=np.array([200.,5.,3.,1.,.2])*scale*(1+shape*np.arange(5))
                        cov=np.diag(y*y*.001)+np.outer(y,y)*.002
                        for c in range(3):
                            for it in (2,3,4):
                                key='Lambda%d_%d_it%d_ICS'%(o[1],c,it)
                                f[key]=(y,edges);f['CovStat_'+key]=(cov,edges,edges)
                return str(file)
            nominal=rootfile('nom.root');norm=rootfile('norm.root',scale=2);v1=rootfile('v1.root',shape=.1);v2=rootfile('v2.root',shape=-.1)
            groups=[{'source_group':'sWeight','variations':[{'source_name':'normalization','variation_name':'normalization','file':norm,'iteration':4}]}]
            bs=[]
            for source in ('binning_first_variable','binning_second_variable'):
                maps={}
                for o in er.OBS:
                    folder=work/source/o[2];(folder/'Output').mkdir(parents=True)
                    for rid,p in [('r000001',v1),('r000002',v2)]:
                        (folder/'Output'/('OutputSpectra'+rid+'.root')).symlink_to(p)
                    er.write_table(folder/'summary.tsv',[{'run_id':'r000001'},{'run_id':'r000002'}]);maps[o[2]]=str(folder)
                bs.append({'source_name':source,'scan_dir_map':maps})
            er.dump(combined/'components_config.json',{'nominal':{'file':nominal},'groups':groups,'binning':{'sources':bs}})
            er.dump(combined/'control_references.json',{})
            er.dump(combined/'run_info.json',{'test_only':True})
            cg=[dict(name='normalization',select={'source_group':'sWeight','source_name':'normalization'},combine_variations='max_abs',apply_barlow=False)]
            cg += [dict(name=s,select={'source_group':'Binning','source_name':s},combine_variations='take_rms',apply_barlow=False) for s in ('binning_first_variable','binning_second_variable')]
            er.dump(combined/'combiner_config.json',{'groups':cg,'barlow':{'enabled':False},'total':{'combine_groups':'quadrature','include_stat':False,'include_groups':[g['name'] for g in cg]}})
            (combined/'tools').mkdir(); shutil.copy2(sys.argv[-1],combined/'tools/combiner.py')
            er.dump(combined/'tools/index.json',{'systematics_final_combiner_v*.py':'combiner.py'})
            rng=np.random.default_rng(42);n=3000;x=rng.uniform(.01,1,n)
            mc=work/'mc.root'
            with uproot.recreate(mc) as f:
                data={'mcJetPt':rng.uniform(5,20,n),'mcJetEta':rng.uniform(-.5,.5,n),'mcD0Pt':rng.uniform(1,10,n),'mcD0Rapidity':rng.uniform(-.5,.5,n)}
                data.update({o[3]:x**(.5+o[0]) for o in er.OBS})
                f.mktree('jets',{k:'float64' for k in data}).extend(data)
            config=er.load_json(SOURCE.with_name('effective_radii_config.json'))
            er.calculate(work,out,config,mc)
            results=er.read_table(out/'all_results.tsv');self.assertEqual(len(results),189)
            for row in results:self.assertLess(abs(float(row['normalization_sym_pct'])),1e-10)
            self.assertEqual(len(er.read_table(out/'effective_radii.tsv')),45)
            self.assertEqual(len(er.read_table(out/'angularity_means.tsv')),18)
            with uproot.open(out/'effective_radii.root') as f:self.assertEqual(f['center/radius'].num_entries,45)
            self.assertTrue((out/'COMPLETE.json').exists())
            info=er.load_json(out/'mc_correlations.json');self.assertEqual(info['n_selected'],n)
            np.testing.assert_allclose(info['rho_mean_proxy'],info['rho_jet'],atol=1e-12)
            rows=er.read_table(out/'components_center.tsv')
            selected=[r for r in rows if r['job_label']=='radius_l11_l051' and r['centrality']=='0' and r['source_name']=='binning_second_variable']
            self.assertEqual(len(selected),4)  # Cartesian, not paired by coincidental run IDs.


if __name__=='__main__':
    unittest.main(argv=[sys.argv[0]],verbosity=2)
