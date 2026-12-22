"""Regression contracts for scientific failures identified in the red-team audit.

Run: source ../env/env.sh; uv run --no-sync python -m unittest test_quant_evaluation -v
"""
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

import eval_quant
import eval_quant_real
from quant_utils import load_method, metrics, read_count_table, spec_entry


def gtf(tid, gene='L', start=1, end=300, chrom='chr1', strand='+', attrs=''):
    base = f'gene_id "{gene}"; transcript_id "{tid}";'
    return (f'{chrom}\tx\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t{base} {attrs}\n'
            f'{chrom}\tx\texon\t{start}\t100\t.\t{strand}\t.\t{base}\n'
            f'{chrom}\tx\texon\t201\t{end}\t.\t{strand}\t.\t{base}\n')


class QuantContracts(unittest.TestCase):
    def test_false_positive_mass_survives_global_normalization(self):
        result = eval_quant.evaluate({'a':100}, {'m':{'a':1, 'false':99}}).set_index('view')
        self.assertAlmostEqual(result.loc['expressed_global','fp_mass_fraction'], .99)
        self.assertGreater(result.loc['expressed_global','mard'], .98)
        self.assertAlmostEqual(result.loc['union_global','l1_mass_fraction'], 1.98)
        self.assertEqual(result.loc['matched_conditional','mard'], 0)

    def test_common_conditional_uses_same_subset_and_both_denominators(self):
        result = eval_quant.evaluate({'a':10, 'b':30, 'c':60},
                                     {'m':{'a':1,'b':3,'false':996}, 'other':{'a':5,'b':15}})
        c = result[result.view=='common_conditional']
        self.assertTrue((c.n==2).all())
        self.assertTrue((c.mard==0).all())
        self.assertGreater(result[(result.method=='m') & (result.view=='common_global')].mard.iloc[0], .9)

    def test_fixed_baseline_targets_do_not_shrink_with_variant_discovery(self):
        result = eval_quant.evaluate({'a':10, 'b':30, 'c':60}, {'variant':{'a':10}}, fixed_common={'a','b'})
        r = result.set_index('view')
        self.assertEqual(r.loc['common_conditional','n'], 1)
        self.assertEqual(r.loc['common_conditional','mard'], 0)
        self.assertEqual(r.loc['fixed_common_conditional','n'], 2)
        self.assertEqual(r.loc['fixed_common_conditional','n_one_zero'], 1)
        self.assertGreater(r.loc['fixed_common_conditional','mard'], .5)
        with self.assertRaises(ValueError):
            eval_quant.evaluate({'a':1}, {'variant':{'a':1}}, fixed_common={'unknown'})

    def test_zero_pairs_and_actual_fold_are_explicit(self):
        v = metrics([1,0],[100,1])
        self.assertAlmostEqual(v['median_fold_difference_positive'],100)
        self.assertEqual(v['n_one_zero'],1)
        self.assertEqual(v['within_2fold_either'],0)
        self.assertLess(v['median_fold_difference_log2p1'],100)
        with self.assertRaises(ValueError): metrics([np.nan],[1])

    def test_real_missing_platform_is_error(self):
        with self.assertRaises(ValueError):
            eval_quant_real.evaluate({('m','pacbio'):{'a':1}})

    def test_real_common_sets_and_exclusive_mass(self):
        r = eval_quant_real.evaluate({('m','pacbio'):{'a':1,'b':3,'false':96},
                                      ('m','ont'):{'a':2,'b':6},
                                      ('n','pacbio'):{'a':1,'b':3},
                                      ('n','ont'):{'a':2,'b':6}})
        c = r[r.view=='common_conditional']
        self.assertTrue((c.n==2).all())
        self.assertTrue((c.mard==0).all())
        self.assertAlmostEqual(r[r.method=='m'].exclusive_mass_x.iloc[0],.96)

    def test_pool_same_chain_and_preserve_chromosome_strand(self):
        with tempfile.TemporaryDirectory() as temp:
            p = Path(temp)
            (p/'pred.gtf').write_text(gtf('a')+gtf('b',start=10,end=290)+gtf('c',chrom='chr2')+gtf('d',strand='-'))
            (p/'counts.tsv').write_text('TXNAME\tGENEID\tsample\na\tL\t2\nb\tL\t3\nc\tL\t7\nd\tL\t11\n')
            vals,audit,_ = load_method(dict(name='b',format='bambu',gtf=str(p/'pred.gtf'),counts=str(p/'counts.tsv')))
            self.assertEqual(sorted(vals.values()),[5,7,11])
            self.assertEqual(audit['n_eligible_transcripts'],4)

    def test_isoquant_selects_discovered_counts_and_rejects_wrong_ids(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)
            (p/'OUT.transcript_models.gtf').write_text(gtf('novel'))
            (p/'OUT.transcript_counts.tsv').write_text('feature_id\tcount\nknown\t99\n')
            (p/'OUT.discovered_transcript_counts.tsv').write_text('feature_id\tcount\nnovel\t12\n')
            e=spec_entry(f'i={p}/OUT.transcript_models.gtf:isoquant')
            self.assertEqual(list(load_method(e)[0].values()),[12])
            e['counts']=str(p/'OUT.transcript_counts.tsv')
            with self.assertRaisesRegex(ValueError,'lack quantification'): load_method(e)
            e['missing_quant_ids_as_zero']={'novel':'Explicit unavailable estimate in frozen historical output'}
            self.assertEqual(list(load_method(e)[0].values()),[0])
            e['missing_quant_ids_as_zero']={'wrong':'Incorrect exception must fail'}
            with self.assertRaises(ValueError): load_method(e)

    def test_marlin_scales_locus_fraction_by_reads(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)
            (p/'pred.gtf').write_text(gtf('L1.0_1',gene='L1')+gtf('L2.0_1',gene='L2',chrom='chr2'))
            (p/'id.tsv').write_text('locus\tlambda\tprior\tpath\ttier\ttheta_reported\nL1\t256\tg0\t0-1\tidentified\t1\nL2\t256\tg0\t0-1\trepresentative\t1\n')
            (p/'stats.tsv').write_text('locus\tn_reads\nL1\t10\nL2\t1000\n')
            (p/'noise.txt').write_text('eps\t0.2\n')
            vals,_,_=load_method(dict(name='m',format='marlin',gtf=str(p/'pred.gtf'),identify=str(p/'id.tsv'),stats=str(p/'stats.tsv'),noise=str(p/'noise.txt')))
            self.assertEqual(sorted(vals.values()),[8,800])

    def test_duplicate_nonfinite_and_negative_quantities_fail(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'c.tsv'
            for body in ['a\t1\na\t2\n','a\tnan\n','a\t-1\n']:
                p.write_text('id\tvalue\n'+body)
                with self.assertRaises(ValueError): read_count_table(p,'id','value')

    def test_direct_assigned_counts_have_unambiguous_units(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)
            (p/'pred.gtf').write_text(gtf('a'))
            (p/'counts.tsv').write_text('transcript_id\tassigned_read_count\tquantification_target\tfamily_id\na\t12.5\ttranscript\t.\n')
            vals,audit,_=load_method(dict(name='m',format='marlin_counts',gtf=str(p/'pred.gtf'),counts=str(p/'counts.tsv')))
            self.assertEqual(list(vals.values()),[12.5])
            self.assertEqual(audit['native_unit'],'posterior_assigned_read_count')

    def test_family_allocation_and_identified_diagnostics_never_double_count(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)
            (p/'pred.gtf').write_text(gtf('a')+gtf('b',chrom='chr2'))
            header='transcript_id\tassigned_read_count\tquantification_target\tfamily_id\n'
            (p/'counts.tsv').write_text(header+'a\t12.5\ttranscript\t.\nb\t30\tfamily\tF1\n')
            e=dict(name='m',format='marlin_counts',gtf=str(p/'pred.gtf'),counts=str(p/'counts.tsv'))
            vals,audit,_=load_method(e)
            self.assertEqual(sum(vals.values()),42.5)
            self.assertEqual(audit['family_allocated_read_mass'],30)
            vals,_,_=load_method(dict(e,reporting_panel='identified_only'))
            self.assertEqual(sum(vals.values()),12.5)
            (p/'counts.tsv').write_text(header+'a\t12.5\ttranscript\tF1\nb\t30\tfamily\tF1\n')
            with self.assertRaisesRegex(ValueError,'cannot both'):load_method(e)
            (p/'counts.tsv').write_text(header+'a\t12.5\tfamily\tF1\nb\t30\tfamily\tF1\n')
            with self.assertRaisesRegex(ValueError,'unique'):load_method(e)
            (p/'counts.tsv').write_text('transcript_id\tassigned_read_count\na\t12.5\nb\t30\n')
            with self.assertRaisesRegex(ValueError,'contract requires'):load_method(e)

    def test_mass_accounting_is_diagnostic_without_changing_reported_eligible_denominator(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)
            (p/'pred.gtf').write_text(gtf('a'))
            (p/'counts.tsv').write_text('transcript_id\tassigned_read_count\tquantification_target\tfamily_id\na\t12.5\ttranscript\t.\n')
            (p/'mass.tsv').write_text('locus\tlambda\tprior\ttotal_modeled_reads\treported_assigned_reads\tunreported_assigned_reads\tbackground_assigned_reads\tunexplained_reads\nL\t256\tg0\t20\t12.5\t2.5\t4\t1\n')
            e=dict(name='m',format='marlin_counts',gtf=str(p/'pred.gtf'),counts=str(p/'counts.tsv'),mass=str(p/'mass.tsv'))
            vals,audit,_=load_method(e)
            self.assertEqual(sum(vals.values()),12.5)
            self.assertEqual(audit['all_structure_mass_accounting']['unreported_assigned_reads'],2.5)
            (p/'mass.tsv').write_text((p/'mass.tsv').read_text().replace('20\t12.5','25\t12.5'))
            with self.assertRaisesRegex(ValueError,'conserve'):load_method(e)


if __name__=='__main__': unittest.main()
