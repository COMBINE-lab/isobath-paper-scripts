"""Technical generator contracts; no assembled-method outcomes are evaluated."""
import gzip
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd
import pysam

from revision_simulate import generate, mutate, sample_fragment, sha, write_gtf
from transcript_matching import Transcript


class SimulationContracts(unittest.TestCase):
    def test_no_error_and_error_length_conservation(self):
        seq='ACGTAAAACCCCGGGGTTTTNNACGT'*10
        rng=np.random.default_rng(812)
        result,counts=mutate(seq,dict(errors_sub_del_ins=[0,0,0],burst_probability=0),rng)
        self.assertEqual(result,seq)
        self.assertEqual(sum(counts.values()),0)
        result,counts=mutate(seq,dict(errors_sub_del_ins=[.03,.03,.03],burst_probability=1),rng)
        self.assertEqual(len(result),len(seq)-counts['deletion']+counts['insertion'])
        self.assertTrue(set(result)<=set('ACGTN'))

    def test_joint_fragment_bounds_and_forced_full_length(self):
        rng=np.random.default_rng(814)
        profile=dict(full_length_probability=[0,0,1],retained_fraction_beta=[1.6,2.4])
        modes=set()
        for length in [150,600,2000,6000]:
            for _ in range(250):
                start,end,mode=sample_fragment(length,profile,rng)
                self.assertTrue(0<=start<end<=length)
                self.assertGreaterEqual(end-start,120)
                modes.add(mode)
        self.assertEqual(modes,{'three_prime','internal','five_prime'})
        self.assertEqual(sample_fragment(2000,dict(full_length_probability=[1,0,1]),rng),(0,2000,'full'))

    def test_small_genome_source_count_and_fastq_contract(self):
        with tempfile.TemporaryDirectory() as temporary:
            p=Path(temporary)
            reference=p/'reference.fa'
            reference.write_text('>chr1\n'+'ACGT'*1000+'\n')
            pysam.faidx(str(reference))
            templates={'a':Transcript('chr1','+',((100,350),(500,750),(900,1200))),
                       'b':Transcript('chr1','+',((100,350),(800,850),(900,1200)))}
            ann=p/'annotation.gtf'
            write_gtf(ann,templates,{'a':'g','b':'g'})
            protocol=dict(inputs={'annotation':{'path':str(ann),'sha256':sha(ann)},'reference':{'path':str(reference),'sha256':sha(reference)}},
                datasets={'fixture':dict(split='development',profile='no_error',role='development',read_seed=99)},
                structure_seeds={'development':87},background_fraction=.05,output_root=str(p/'generated'),
                profiles={'no_error':dict(full_length_probability=[1,0,1],retained_fraction_beta=[3,1],errors_sub_del_ins=[0,0,0],burst_probability=0,polya_if_retained=0,quality_phred=30)},
                roster=[dict(split='development',simulation_gene_id='gene0',templates=['a','b'],calibration_control=True,
                             annotation_regime='complete',depth=20,chrom='chr1',start=100,end=1200)])
            proto=p/'protocol.json';proto.write_text(json.dumps(protocol))
            generate(proto,'fixture')
            out=p/'generated/fixture'
            with pysam.FastxFile(str(out/'reads.fastq.gz')) as f:
                reads=list(f)
            mapping=pd.read_csv(out/'read_to_isoform.tsv.gz',sep='\t')
            counts=pd.read_csv(out/'truth_reads.tsv',sep='\t')
            self.assertEqual(len(reads),21)
            self.assertEqual([r.name for r in reads],mapping.read_id.tolist())
            self.assertTrue(all(len(r.sequence)==len(r.quality)>0 for r in reads))
            self.assertEqual(int(counts.reads.sum()),20)
            self.assertEqual(int((mapping.component=='signal').sum()),20)
            self.assertEqual(int((mapping.component=='background').sum()),1)
            record=json.loads((out/'generated.json').read_text())
            self.assertFalse(record['outcome_scored'])
            self.assertEqual(record['counts']['signal_reads'],20)


if __name__=='__main__':unittest.main()
