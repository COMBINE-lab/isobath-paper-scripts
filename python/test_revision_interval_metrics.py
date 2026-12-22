from pathlib import Path
import json
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

from revision_interval_metrics import interval_diagnostics
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from revision_simulation_intervals import evaluate


class ConditionalIntervalContracts(unittest.TestCase):
    def fixture(self):
        tc=pd.DataFrame([dict(transcript=tid,locus='L',in_locus=True,path=path,projected_path_in_graph=path!='.',
                            intron_chain_preserved=path!='.',exact_full_transcript_in_graph=path!='.') for tid,path in [('t1','1'),('t2','2'),('t3','.')]])
        identify=pd.DataFrame([dict(locus='L',path=p,prior='g0',tier=t,**{'lambda':64}) for p,t in [('1','representative'),('2','member'),('3','identified')]])
        families=pd.DataFrame([dict(locus='L',family='0',members='1,2',representative='1',reported=True,theta=.3,prior='g0',**{'lambda':64})])
        counts=pd.DataFrame([dict(transcript_id='L.1',locus='L',quantification_target='family',family_id='L.0',theta=.3,theta_lo=.25,theta_hi=.35,
                                 assigned_read_count=42.,interval_delta=1.9207294103,interval_scope='full_candidate_support_conditional'),
                             dict(transcript_id='L.3',locus='L',quantification_target='transcript',family_id='.',theta=0.,theta_lo=0.,theta_hi=.1,
                                  assigned_read_count=0.,interval_delta=1.9207294103,interval_scope='full_candidate_support_conditional')])
        source=pd.Series({'t1':10.,'t2':20.,'t3':70.})
        return counts,families,identify,tc,source

    def test_full_family_target_and_unmappable_truth_denominator_are_preserved(self):
        summary,targets,eligibility,status=interval_diagnostics(*self.fixture(),64)
        family=targets[targets.quantification_target=='family'].iloc[0]
        self.assertEqual(family.source_reads_whole_locus,100)
        self.assertEqual(family.source_reads_target,30)
        self.assertAlmostEqual(family.truth_fraction_whole_locus,.3)
        self.assertTrue(family.covered)
        self.assertEqual(family.assigned_read_count,42) # No theta-to-count interval conversion.
        self.assertAlmostEqual(family.width,.1)
        eligible=eligibility.set_index('stage')
        self.assertEqual(eligible.loc['all_source_truth','source_reads'],100)
        self.assertEqual(eligible.loc['projected_chain_in_graph','source_reads'],30)
        self.assertFalse(status.set_index('transcript').loc['t3','reported_target_supported'])
        overall=summary[summary.stratification=='all'].set_index('panel')
        self.assertEqual(overall.loc['all_reported_targets','n_zero_truth_targets'],1)
        self.assertEqual(overall.loc['positive_source_truth_targets','n_reported'],1)
        self.assertTrue(targets.interval_status.eq('legacy_status_unavailable').all())
        self.assertTrue(targets.interval_nonconverged_fits.isna().all())
        self.assertEqual(overall.loc['all_reported_targets','n_legacy_status_unavailable'],2)

    def test_conservative_optimizer_bounds_are_retained_and_separately_stratified(self):
        counts,families,identify,tc,source=self.fixture()
        counts['interval_status']=['converged_outer_bound','conservative_optimizer_limit']
        counts['interval_nonconverged_fits']=[0,2];counts['interval_max_optimality_gap']=[1e-8,np.inf]
        counts.loc[0,'theta_lo']=.31 # converged outer interval misses the family's true .3
        counts.loc[1,'theta_hi']=1. # conservative interval still includes the zero-truth target
        summary,targets,_,_=interval_diagnostics(counts,families,identify,tc,source,64)
        overall=summary[(summary.stratification=='all')&(summary.panel=='all_reported_targets')].iloc[0]
        self.assertEqual((overall.n_reported,overall.n_valid,overall.n_conservative_optimizer_limit),(2,2,1))
        self.assertEqual(overall.coverage,.5)
        status=summary[(summary.stratification=='interval_status')&(summary.panel=='all_reported_targets')].set_index('stratum')
        self.assertEqual(status.loc['converged_outer_bound','coverage'],0.)
        self.assertEqual(status.loc['conservative_optimizer_limit','coverage'],1.)
        self.assertEqual(targets.set_index('transcript_id').loc['L.3','interval_nonconverged_fits'],2)
        self.assertTrue(np.isinf(overall.max_interval_optimality_gap))

    def test_not_computed_targets_remain_explicit_and_full_fit_limits_allow_zero_profile_failures(self):
        counts,families,identify,tc,source=self.fixture()
        counts['interval_status']=['conservative_optimizer_limit','not_computed']
        counts['interval_nonconverged_fits']=[0,0];counts['interval_max_optimality_gap']=[.1,np.nan]
        counts.loc[1,['theta_lo','theta_hi']]=np.nan
        summary,targets,_,_=interval_diagnostics(counts,families,identify,tc,source,64)
        overall=summary[(summary.stratification=='all')&(summary.panel=='all_reported_targets')].iloc[0]
        self.assertEqual((overall.n_reported,overall.n_valid,overall.n_not_computed),(2,1,1))
        self.assertEqual(overall.n_missing_or_invalid_interval,1)
        self.assertEqual(overall.coverage,1.)
        self.assertEqual(len(targets),2)

    def test_solver_status_schema_rejects_partial_unknown_and_inconsistent_values(self):
        counts,families,identify,tc,source=self.fixture()
        counts['interval_status']='converged_outer_bound'
        with self.assertRaisesRegex(ValueError,'Incomplete interval solver-status'):interval_diagnostics(counts,families,identify,tc,source,64)
        counts['interval_nonconverged_fits']=0;counts['interval_max_optimality_gap']=0.
        for field,value,reason in [('interval_status','optimistic','Unknown interval solver'),('interval_nonconverged_fits',-1,'nonnegative integer'),
                                  ('interval_nonconverged_fits',1,'Converged interval'),('interval_max_optimality_gap',np.nan,'nonnegative'),
                                  ('interval_max_optimality_gap',np.inf,'finite optimality gap'),
                                  ('interval_status','not_computed','missing endpoints')]:
            invalid=counts.copy();invalid.loc[0,field]=value
            with self.assertRaisesRegex(ValueError,reason):interval_diagnostics(invalid,families,identify,tc,source,64)

    def test_unknown_family_member_and_disabled_interval_scope_are_rejected(self):
        counts,families,identify,tc,source=self.fixture()
        families.loc[0,'members']='1,99'
        with self.assertRaisesRegex(ValueError,'full candidate support'):
            interval_diagnostics(counts,families,identify,tc,source,64)
        counts,families,identify,tc,source=self.fixture();counts.loc[0,'interval_scope']='reported_support'
        with self.assertRaisesRegex(ValueError,'conditioning scope'):
            interval_diagnostics(counts,families,identify,tc,source,64)

    def test_no_reported_targets_still_reports_all_truth_and_missing_support(self):
        counts,families,identify,tc,source=self.fixture()
        summary,targets,eligibility,status=interval_diagnostics(counts.iloc[:0],families,identify,tc,source,64)
        self.assertEqual(len(targets),0)
        self.assertTrue(summary.n_reported.eq(0).all())
        self.assertFalse(status.reported_target_supported.any())
        self.assertEqual(eligibility.set_index('stage').loc['all_source_truth','source_reads'],100)

    def test_locked_interval_cli_rejects_before_reading_run_or_creating_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp);protocol=base/'protocol.json'
            protocol.write_text(json.dumps({'datasets':{'locked':{'role':'locked_validation'}}}))
            with self.assertRaisesRegex(ValueError,'locked dataset requires'):
                evaluate(protocol,'locked',base/'missing_run',64,base/'forbidden_output')
            self.assertFalse((base/'forbidden_output').exists())


if __name__=='__main__':unittest.main()
