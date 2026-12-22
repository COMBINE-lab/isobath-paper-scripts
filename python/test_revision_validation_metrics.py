import json
import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
import pysam

from transcript_matching import Transcript,chain_key
from revision_validation_metrics import (fixed_chain_loci,junction_corroboration,structural_bootstrap,
    structural_panels,within_locus_agreement,within_locus_bootstrap)

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from revision_validation_score import score,verify_completed
from revision_validation_benchmark import METHODS,write_sirv_records
from revision_simulate import sha


class BiologicalScoreContracts(unittest.TestCase):
    def test_full_includes_mono_and_clusters_both_strands_on_seven_contigs(self):
        truth={f't{i}{strand}':Transcript(f'SIRV{i}',strand,((10,20),(40,60))) for i in range(1,8) for strand in ['+','-']}
        truth['mono']=Transcript('SIRV1','+',((100,150),))
        pred=dict(truth);pred['duplicate']=truth['t1+']
        rows,units,details=structural_panels({'a':pred,'b':pred},truth,truth,set())
        full=rows[(rows.method=='a')&(rows.metric=='full')&(rows.end_tolerance==0)&(rows.stratum=='all')].iloc[0]
        self.assertEqual((full.n_truth,full.n_pred,full.tp_truth),(15,16,15))
        self.assertEqual(len(units.unit.unique()),7)
        ci,diff=structural_bootstrap(units,n=40,seed=7)
        self.assertTrue(ci.n_units.eq(7).all())
        self.assertTrue(np.allclose(diff.difference.dropna(),0))
        self.assertTrue(np.allclose(diff.lo.dropna(),0))

    def test_withheld_end_variant_stays_in_denominator_and_is_not_double_matched(self):
        tx=Transcript('SIRV1','+',((10,20),(40,60)))
        other=Transcript('SIRV1','+',((11,20),(40,60)))
        rows,units,details=structural_panels({'m':{'p':tx}},{'kept':tx,'held':other},{'kept':tx},{'held'})
        full=rows[(rows.metric=='full')&(rows.end_tolerance==50)]
        self.assertEqual(full[full.stratum=='all'].iloc[0].tp_truth,1)
        held=full[full.stratum=='withheld_discovery'].iloc[0]
        self.assertEqual((held.n_truth,held.n_pred,held.tp_truth,held.withheld_indistinguishable_from_annotation),(1,0,0,1))

    def test_locus_union_keeps_exclusive_mass_and_common_renormalization_is_explicit(self):
        a=Transcript('chr1','+',((10,20),(40,60)))
        b=Transcript('chr1','+',((10,25),(40,60)))
        ka,kb=chain_key(a),chain_key(b)
        est={('m','pacbio'):{ka:50,kb:50},('m','ont'):{ka:100}}
        mapping,units=fixed_chain_loci({'m:pacbio':{'a':a,'b':b},'m:ont':{'a':a}}, {})
        frame=within_locus_agreement(est,mapping)
        self.assertEqual(len(set(mapping.values())),1)
        by_view=frame.set_index('view')
        self.assertAlmostEqual(by_view.loc['union','l1_mass_fraction'],1)
        self.assertAlmostEqual(by_view.loc['common_locus_mass','l1_mass_fraction'],.5)
        self.assertAlmostEqual(by_view.loc['common_conditional','l1_mass_fraction'],0)
        ci,_=within_locus_bootstrap(frame,n=30,seed=8)
        self.assertTrue(np.allclose(ci.estimate,ci.lo))
        self.assertTrue(np.allclose(ci.estimate,ci.hi))

    def test_junction_corroboration_distinguishes_strand_and_call_from_read_support(self):
        tx=Transcript('chr1','+',((10,20),(40,60)));j=('chr1','+',20,40)
        models={('m','pacbio'):{'a':tx},('m','ont'):{}}
        rows,summary=junction_corroboration(models,{}, {'pacbio':{j:5},'ont':{j:2,('chr1','-',20,40):100}})
        self.assertEqual(rows.iloc[0].other_reads,2)
        self.assertFalse(rows.iloc[0].other_platform_called)
        self.assertEqual(summary.iloc[0].fraction_other_at_least2,1)

    def test_template_is_rejected_before_reading_method_outputs_or_creating_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp);config=base/'config.json';config.write_text(json.dumps({'status':'template'}))
            with self.assertRaisesRegex(ValueError,'Finalize revised settings'):
                score(config,{},base/'forbidden_output')
            self.assertFalse((base/'forbidden_output').exists())

    def test_all_100_synthetic_jobs_exercise_scoring_without_accessing_validation(self):
        # The gate is stubbed ONLY for this isolated synthetic fixture; no production data paths
        # enter the config. The production CLI has no bypass option.
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp)
            def record(path):return dict(path=str(path),sha256=sha(path),bytes=path.stat().st_size)
            truth={f'T{i}':Transcript(f'SIRV{i}','+',((10,20),(40,60))) for i in range(1,8)}
            all_tx={**truth,'human':Transcript('chr1','+',((10,20),(40,60)))}
            truth_path=base/'truth.gtf';write_sirv_records(truth_path,truth)
            protocols=base/'protocol.json';protocols.write_text(json.dumps({'datasets':{'h1':{},'endoderm':{}}}))
            regimes={}
            for name in ['complete','withheld_1729','withheld_2718','withheld_31415']:
                held=set() if name=='complete' else {'T1','T2'}
                ann=base/f'{name}.gtf';sirv_ann=base/f'{name}.sirv.gtf';ids=base/f'{name}.ids'
                write_sirv_records(ann,{t:tx for t,tx in all_tx.items() if t not in held})
                write_sirv_records(sirv_ann,{t:tx for t,tx in truth.items() if t not in held});ids.write_text('\n'.join(sorted(held)))
                regimes[name]=dict(annotation=record(ann),sirv_annotation=record(sirv_ann),withheld_ids=record(ids))
            libraries={}
            for sample in ['h1','endoderm']:
                for platform in ['pacbio','ont']:
                    name=f'{sample}_{platform}';bam=base/f'{name}.bam'
                    with pysam.AlignmentFile(bam,'wb',header={'HD':{'VN':'1.6'},'SQ':[{'SN':tx.chrom,'LN':1000} for tx in all_tx.values()]}) as target:
                        for i,tx in enumerate(all_tx.values()):
                            read=pysam.AlignedSegment(target.header);read.query_name=f'{name}_{i}';read.query_sequence='A'*30
                            read.reference_id=i;read.reference_start=10;read.cigartuples=[(0,10),(3,20),(0,20)];read.flag=0;read.mapping_quality=60
                            read.set_tag('ts','+');target.write(read)
                    libraries[name]=dict(biosample=sample,platform=platform,bam=record(bam),sirv_bam=record(bam))
            model={f'L{i}.0_1':tx for i,tx in enumerate(all_tx.values())};gtf=base/'model.gtf';write_sirv_records(gtf,model)
            # StringTie attributes are independent native TPM and longcov count-support estimators.
            st=base/'st.gtf'
            st.write_text('\n'.join(line+' TPM "10"; longcov "10";' if '\ttranscript\t' in line else line for line in gtf.read_text().splitlines())+'\n')
            direct=base/'direct.tsv';direct.write_text('transcript_id\tassigned_read_count\tquantification_target\tfamily_id\n'+''.join(f'{tid}\t10\ttranscript\t.\n' for tid in model))
            iq=base/'iq.tsv';iq.write_text('feature_id\tcount\n'+''.join(f'{tid}\t10\n' for tid in model))
            bambu=base/'bambu.tsv';bambu.write_text('TXNAME\tGENEID\tsample\n'+''.join(f'{tid}\tg\t10\n' for tid in model))
            identify=base/'identify.tsv';identify.write_text('locus\tpath\tlambda\tprior\ttier\ttheta_reported\n'+''.join(f'L{i}\t0-1\t256\tg0\tidentified\t1\n' for i in range(len(model))))
            stats=base/'stats.tsv';stats.write_text('locus\tn_reads\n'+''.join(f'L{i}\t10\n' for i in range(len(model))))
            noise=base/'noise.txt';noise.write_text('eps\t0\n')
            entries={
                'marlin_frozen_baseline':dict(format='marlin',gtf=str(gtf),identify=str(identify),stats=str(stats),noise=str(noise)),
                'marlin_revised':dict(format='marlin_counts',gtf=str(gtf),counts=str(direct),family_policy='representative_allocation'),
                'bambu':dict(format='bambu',gtf=str(gtf),counts=str(bambu)),
                'isoquant':dict(format='isoquant',gtf=str(gtf),counts=str(iq)),
                'stringtie3':dict(format='stringtie',gtf=str(st))}
            assays={'whole_library':{'annotation_regimes':['complete']},'standalone_sirv':{'annotation_regimes':list(regimes)}}
            jobs=[dict(library=library,assay=assay,regime=regime,method=method) for library in libraries for assay,d in assays.items() for regime in d['annotation_regimes'] for method in METHODS]
            reference=base/'reference.fa';reference.write_text('synthetic reference')
            executable=base/'executable';executable.write_text('synthetic executable')
            c=dict(kind='SYNTHETIC_UNIT_TEST_FIXTURE',protocol=record(protocols),sirv_truth=record(truth_path),regimes=regimes,libraries=libraries,
                   reference=record(reference),methods={name:dict(executable=record(executable)) for name in METHODS},
                   assays=assays,job_order=jobs,jobs_expected=100,output_root=str(base/'method_outputs'),threads=1)
            config=base/'config.json';config.write_text(json.dumps(c))
            for job in jobs:
                directory=Path(c['output_root']).joinpath(job['library'],job['assay'],job['regime'],job['method']);directory.mkdir(parents=True)
                entry=dict(entries[job['method']],name=job['method'],dataset=libraries[job['library']]['platform'])
                files=[record(Path(entry[field])) for field in ['gtf','counts','identify','stats','noise'] if field in entry]
                (directory/'fixture.time').write_text('User time (seconds): 0.1\nSystem time (seconds): 0.2\nElapsed (wall clock) time (h:mm:ss or m:ss): 0:00.4\nMaximum resident set size (kbytes): 123\n')
                commands=[dict(stage='fixture',sampled_max_process_tree_threads=1,sampled_max_sum_process_tree_rss_kib=123)]
                files.append(record(directory/'fixture.time'))
                shared=[libraries[job['library']]['bam'],regimes[job['regime']]['annotation' if job['assay']=='whole_library' else 'sirv_annotation'],record(reference),record(executable)]
                (directory/'run.json').write_text(json.dumps(dict(status='complete',job=job,configuration_sha256=sha(config),inputs=shared,outputs=files,quant_entry=entry,commands=commands)))
            with patch('revision_validation_score.verify_access',return_value={'freeze_path':'synthetic_fixture_only'}),patch('revision_validation_score.validation_gate.verify'),patch('revision_validation_score.verify_runtime_dependencies'),contextlib.redirect_stdout(io.StringIO()):
                score(config,{},base/'scored')
            result=json.loads((base/'scored/evaluation.json').read_text())
            self.assertEqual((result['status'],result['n_method_runs'],result['n_paired_contexts']),('complete',100,10))
            self.assertTrue(all(Path(item['path']).is_relative_to(base) for item in result['inputs']))
            table=pd.read_csv(base/'scored/h1/whole_library/complete/pacbio/structure.tsv',sep='\t')
            self.assertTrue(table[table.stratum=='all'].f1.eq(1).all())
            self.assertEqual(len(pd.read_csv(base/'scored/runtime_stages.tsv',sep='\t')),100)
            self.assertTrue((base/'scored/endoderm/standalone_sirv/withheld_31415/sirv/within_locus.ci.count_support.tsv').exists())
            # A matching completed job cannot redirect its quantification entry to an unhashed file.
            first=jobs[0];run=Path(c['output_root']).joinpath(first['library'],first['assay'],first['regime'],first['method'],'run.json')
            original=run.read_text();recorded=json.loads(original);recorded['quant_entry']['gtf']=str(base/'unrecorded.gtf')
            run.write_text(json.dumps(recorded))
            with self.assertRaisesRegex(ValueError,'not bound to completed'):verify_completed(config,c)
            run.write_text(original)
            Path(libraries[first['library']]['bam']['path']).write_bytes(b'changed BAM after inference')
            with self.assertRaisesRegex(ValueError,'inference input changed'):verify_completed(config,c)


if __name__=='__main__':unittest.main()
