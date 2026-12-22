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

from eval_quant import evaluate
from revision_simulate import sha,write_gtf
from revision_simulation_metrics import OFF_REGION,abundance_bootstrap,region_assignment,structural_panels
from revision_validation_metrics import structural_bootstrap
from transcript_matching import Transcript,chain_key,match_transcripts

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from revision_simulation_validation_run import METHODS,run,verify_prepared_inputs
from revision_simulation_validation_score import score,score_dataset


class RegisteredRegionContracts(unittest.TestCase):
    def fixture(self):
        regions=[dict(simulation_gene_id=f'g{i}',chrom='chr1',strand='+',start=i*200,end=i*200+100,
                      depth=10,annotation_regime='complete',calibration_control=False) for i in range(3)]
        truth={'t0':Transcript('chr1','+',((10,20),(40,60))),'t1':Transcript('chr1','+',((210,220),(240,260)))}
        pred={**truth,'off':Transcript('chr2','+',((10,20),(40,60)))}
        metadata=pd.DataFrame([dict(transcript=f't{i}',gene=f'g{i}',reads=10*(i+1),origin='reference_template',annotation_exact=True) for i in range(2)]).set_index('transcript')
        return regions,truth,pred,metadata

    def test_primary_keeps_off_region_false_calls_and_all_zero_call_regions(self):
        regions,truth,pred,metadata=self.fixture()
        rows,units,details,pdets,mapping=structural_panels({'m':pred},truth,truth,metadata,regions)
        full=rows[(rows.metric=='full')&(rows.end_tolerance==50)&(rows.stratum=='all')].iloc[0]
        self.assertEqual(full.n_pred,3)
        self.assertEqual(full.tp_truth,len(match_transcripts(pred,truth,50)))
        self.assertAlmostEqual(full.f1,.8)
        self.assertEqual(region_assignment(pred['off'],regions)['unit'],OFF_REGION)
        self.assertEqual(set(units.unit),{'g0','g1','g2',OFF_REGION})
        ci,_=structural_bootstrap(units,n=50,resampling_unit='registered_gene_region',fixed_units=[OFF_REGION])
        self.assertTrue(ci.n_units.eq(3).all());self.assertTrue(ci.n_fixed_units.eq(1).all())

    def test_global_bootstrap_point_denominators_retain_off_region_mass(self):
        regions,truth,pred,metadata=self.fixture()
        _,_,_,_,mapping=structural_panels({'m':pred},truth,truth,metadata,regions)
        values={chain_key(tx):(30. if tid=='off' else float(metadata.loc[tid,'reads'])) for tid,tx in pred.items()}
        raw={chain_key(tx):float(metadata.loc[tid,'reads']) for tid,tx in truth.items()}
        primary=evaluate(raw,{'m':values},set(raw)).set_index(['method','view'])
        ci,_=abundance_bootstrap(raw,{'m':values},mapping,regions,set(raw),n=30)
        for row in ci.itertuples():self.assertAlmostEqual(row.estimate,primary.loc[('m',row.view),row.endpoint])
        self.assertTrue(ci.off_region_native_mass.eq(30).all())

    def test_combined_scoring_body_exercises_all_methods_tolerances_strata_and_sensitivities(self):
        regions,truth,pred,metadata=self.fixture()
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'source';source.mkdir();out=root/'out';out.mkdir()
            protocol=root/'protocol.json';protocol.write_text('{}')
            write_gtf(source/'truth.gtf',truth,metadata.gene.to_dict());write_gtf(source/'annotation.gtf',truth,metadata.gene.to_dict())
            metadata.reset_index().to_csv(source/'truth_counts.tsv',sep='\t',index=False)
            metadata.reset_index()[['transcript','reads']].to_csv(source/'truth_reads.tsv',sep='\t',index=False)
            gtf=root/'pred.gtf';write_gtf(gtf,pred,{**metadata.gene.to_dict(),'off':'off'})
            counts=root/'counts.tsv';counts.write_text('transcript_id\tassigned_read_count\tquantification_target\tfamily_id\n'+''.join(f'{tid}\t{30 if tid=="off" else metadata.loc[tid,"reads"]}\ttranscript\t.\n' for tid in pred))
            manifest=dict(methods=[dict(name=method,format='marlin_counts',gtf=str(gtf),counts=str(counts)) for method in METHODS])
            outputs=score_dataset(protocol,'synthetic_fixture',manifest,regions,source,out,{})
            self.assertTrue((out/'quant.union_sensitivity.ci.count_support.tsv').exists())
            self.assertTrue((out/'structure.difference_ci.tsv').exists())
            self.assertTrue((out/'quant.strata.native.tsv').exists())
            table=pd.read_csv(out/'quant.native.tsv',sep='\t')
            self.assertTrue(table.fp_mass_fraction.eq(.5).all())
            self.assertGreater(len(outputs),20)
            ci=pd.read_csv(out/'within_region.ci.native.tsv',sep='\t')
            self.assertTrue(ci.n_resampling_units.eq(3).all());self.assertTrue(ci.n_fixed_units.eq(1).all())
            self.assertTrue((out/'off_region.structure.tsv').exists())

    def test_prepared_truth_metadata_is_revalidated_against_frozen_generation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'fixture';source.mkdir()
            def rec(path):return dict(path=str(path),sha256=sha(path))
            filenames=['truth.gtf','truth_reads.tsv','truth_counts.tsv','read_to_isoform.tsv.gz','annotation.gtf','reads.bam','reads.bam.bai','reference.fa']
            for name in filenames:(source/name).write_text('fixture')
            files={name:sha(source/name) for name in filenames}
            gen=dict(dataset='fixture',protocol_sha256='original',files=dict(files,**{'reads.fastq.gz':'fastq'}))
            align=dict(dataset='fixture',protocol_sha256='original',files=files,reads_sha256='fastq',reference=rec(source/'reference.fa'))
            (source/'generated.json').write_text(json.dumps(gen));(source/'alignment.json').write_text(json.dumps(align))
            info={field:rec(source/name) for field,name in [('truth_gtf','truth.gtf'),('truth_counts','truth_reads.tsv'),('annotation','annotation.gtf'),('bam','reads.bam'),('generation','generated.json'),('alignment','alignment.json')]}
            c=dict(reference=rec(source/'reference.fa'),libraries={'fixture':info});p=dict(output_root=str(root),generation_protocol={'sha256':'original'})
            verify_prepared_inputs(c,p)
            (source/'truth_counts.tsv').write_text('edited stratum label')
            with self.assertRaisesRegex(ValueError,'Registered source truth'):verify_prepared_inputs(c,p)

    def test_all20_jobs_four_profiles_and180_units_exercise_combined_wrapper(self):
        # Only synthetic temporary files enter this fixture. The production CLI has no gate bypass.
        regions,truth,pred,metadata=self.fixture()
        regions += [dict(regions[0],simulation_gene_id=f'z{i:03}',start=1000+i*200,end=1100+i*200) for i in range(177)]
        for region in regions:region['split']='validation'
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            def rec(path):return dict(path=str(path),sha256=sha(path),bytes=path.stat().st_size)
            datasets={f'fixture_{i}':{'role':'locked_validation'} for i in range(4)}
            protocol=root/'protocol.json';protocol.write_text(json.dumps(dict(output_root=str(root/'sources'),datasets=datasets,roster=regions)))
            gtf=root/'pred.gtf';write_gtf(gtf,pred,{**metadata.gene.to_dict(),'off':'off'})
            counts=root/'counts.tsv';counts.write_text('transcript_id\tassigned_read_count\tquantification_target\tfamily_id\n'+''.join(f'{tid}\t{30 if tid=="off" else metadata.loc[tid,"reads"]}\ttranscript\t.\n' for tid in pred))
            libraries={}
            for dataset in datasets:
                source=root/'sources'/dataset;source.mkdir(parents=True)
                write_gtf(source/'truth.gtf',truth,metadata.gene.to_dict());write_gtf(source/'annotation.gtf',truth,metadata.gene.to_dict())
                metadata.reset_index().to_csv(source/'truth_counts.tsv',sep='\t',index=False)
                metadata.reset_index()[['transcript','reads']].to_csv(source/'truth_reads.tsv',sep='\t',index=False)
                (source/'generated.json').write_text(json.dumps(dict(files={name:sha(source/name) for name in ['truth.gtf','truth_reads.tsv']})))
                libraries[dataset]=dict(platform='pacbio',truth_gtf=rec(source/'truth.gtf'),truth_counts=rec(source/'truth_reads.tsv'))
            binary=root/'binary';binary.write_text('SYNTHETIC')
            c=dict(protocol=rec(protocol),libraries=libraries,methods={'marlin_revised':dict(executable=rec(binary),quant_lambda=64)},threads=1,output_root=str(root/'runs'))
            config=root/'config.json';config.write_text(json.dumps(c))
            for dataset in datasets:
                for method in METHODS:
                    directory=root/'runs'/dataset/'whole_library/complete'/method;directory.mkdir(parents=True)
                    timing=directory/'fixture.time';timing.write_text('Elapsed (wall clock) time (h:mm:ss or m:ss): 0:00.4\nMaximum resident set size (kbytes): 123\n')
                    entry=dict(name=method,format='marlin_counts',gtf=str(gtf),counts=str(counts))
                    (directory/'run.json').write_text(json.dumps(dict(status='complete',configuration_sha256=sha(config),job=dict(library=dataset,assay='whole_library',regime='complete',method=method),inputs=[],outputs=[rec(gtf),rec(counts),rec(timing)],quant_entry=entry,
                        commands=[dict(stage='fixture',sampled_max_process_tree_threads=1,sampled_max_sum_process_tree_rss_kib=123)])))
                profile=root/'runs'/dataset/'conditional_profile';profile.mkdir()
                (profile/'run.json').write_text(json.dumps(dict(status='complete',dataset=dataset,intervals=True,binary=rec(binary),primary_estimates_unchanged=True,configuration_sha256=sha(config),inputs=[],outputs={},commands=[])))
            def fixture_intervals(protocol_path,dataset,run_dir,lam,out,access):
                self.assertTrue(out.is_relative_to(root));out.mkdir()
                pd.DataFrame([dict(transcript=tid,n_generated_full=1,n_complete_chain_ends50=1) for tid in truth]).to_csv(out/'complete_read_support.tsv',sep='\t',index=False)
            with patch('revision_simulation_validation_score.verify_access',return_value={'freeze_path':'synthetic_fixture_only'}),patch('revision_simulation_validation_score.validation_gate.verify'),patch('revision_simulation_validation_score.verify_runtime_dependencies'),patch('revision_simulation_validation_score.interval_evaluate',side_effect=fixture_intervals),patch('revision_simulation_within_locus.require_access',return_value=None),contextlib.redirect_stdout(io.StringIO()):
                score(config,{name:root/'fixture_access' for name in datasets},root/'scored')
            result=json.loads((root/'scored/evaluation.json').read_text())
            self.assertEqual((result['status'],result['n_method_runs'],result['n_conditional_profiles']),('complete',20,4))
            self.assertEqual(len(pd.read_csv(root/'scored/runtime.primary_stages.tsv',sep='\t')),20)
            table=pd.read_csv(root/'scored/fixture_3/structure.ci.tsv',sep='\t')
            self.assertTrue(table.n_units.eq(180).all())

    def test_locked_runner_template_rejected_before_output_or_input_access(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);config=root/'config.json';config.write_text(json.dumps({'status':'template'}))
            with self.assertRaisesRegex(ValueError,'Finalize the locked simulation configuration'):run(config,{})
            self.assertEqual(set(root.iterdir()),{config})


if __name__=='__main__':unittest.main()
