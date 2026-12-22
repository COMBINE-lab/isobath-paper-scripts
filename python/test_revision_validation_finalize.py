"""Final configuration binding contracts; no validation input or inference is used."""
import copy
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import revision_validation_finalize as binder


class FinalConfigurationContracts(unittest.TestCase):
    def test_preset_equivalence_normalizes_numeric_lists_but_keeps_scientific_options(self):
        a={'lambda':'64.0','guided_factors':'0.0','out':'a','loci':'one','min_unique':1}
        b={'lambda':'64','guided_factors':'0','out':'b','loci':'two','min_unique':1}
        self.assertEqual(binder.canonical_options(a,'solve'),binder.canonical_options(b,'solve'))
        b['min_unique']=2
        self.assertNotEqual(binder.canonical_options(a,'solve'),binder.canonical_options(b,'solve'))

    def test_missing_platform_and_duplicate_proofs_are_rejected(self):
        for values in [[],['pacbio=a'],['pacbio=a','pacbio=b'],['pacbio=a','other=b']]:
            with self.assertRaises(ValueError):binder.paired_arguments(values,'proof')

    def test_configuration_binding_does_not_mutate_template_or_grant_access(self):
        template=dict(status='template_requires_final_revised_build_and_settings',kind='locked_simulation_benchmark',
            methods={'marlin_revised':None,'control':{'retained':True}},threads=16,jobs=2,jobs_expected=20,
            job_order=list(range(20)),profile_threads=8,conditional_profiles=True)
        original=copy.deepcopy(template)
        result=binder.make_configuration(template,{'fixed':True},{'path':'inventory'})
        self.assertEqual(template,original)
        self.assertEqual(result['methods']['control'],original['methods']['control'])
        self.assertEqual(result['status'],'frozen_candidate')
        self.assertNotIn('access',result)
        self.assertEqual(result['dependencies'],{'path':'inventory'})
        biological=dict(template,status='template_requires_revised_build_and_development_selected_settings',
            kind='biological_validation_benchmark',jobs_expected=100,job_order=list(range(100)))
        self.assertEqual(binder.make_configuration(biological,{}, {})['jobs_expected'],100)
        for field,value in [('threads',8),('jobs',4),('jobs_expected',19),('profile_threads',16),('conditional_profiles',False)]:
            with self.assertRaises(ValueError):binder.make_configuration(dict(template,**{field:value}),{}, {})

    def test_write_new_bundle_refuses_overwrite(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as directory:
            out=Path(directory)/'candidate'
            binder.write_bundle(out,{'bio':1},{'sim':2},{'status':'bound_not_frozen_or_authorized'})
            with self.assertRaises(FileExistsError):binder.write_bundle(out,{'bio':9},{}, {})
            self.assertEqual(json.loads((out/'biological.json').read_text()),{'bio':1})
            self.assertEqual(set(p.name for p in out.iterdir()),{'biological.json','simulation.json','selection.json'})

    def test_replay_must_be_development_complete_and_same_binary(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as directory:
            path=Path(directory)/'run.json'
            preset={'context':{'resolved_options':{'preset':'pacbio'}}}
            for replay in [dict(role='locked_validation',status='complete',binary_sha256='hash'),
                           dict(role='development',status='failed',binary_sha256='hash'),
                           dict(role='development',status='complete',binary_sha256='different')]:
                path.write_text(json.dumps(replay))
                with patch.object(binder,'marker',return_value=preset):
                    with self.assertRaises(ValueError):binder.verify_preset_replay('pacbio','preset',path,{'sha256':'hash'})

    def test_unlisted_scientific_preset_difference_is_rejected(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as directory:
            path=Path(directory)/'run.json';path.write_text(json.dumps(dict(role='development',status='complete',binary_sha256='hash')))
            preset={'context':{'resolved_options':{'preset':'pacbio'},'build_resolved_options':{'min_mapq':2},'solve_resolved_options':{}}}
            invocation={'thread_allocation':{'total':16}}
            build={'context':{'resolved_options':{'min_mapq':1},'invocation':invocation}}
            solve={'context':{'resolved_options':{},'invocation':invocation}}
            with patch.object(binder,'marker',side_effect=[preset,build,solve]),patch.object(binder,'check_selected_options'):
                with self.assertRaisesRegex(ValueError,'different build settings'):
                    binder.verify_preset_replay('pacbio','preset',path,{'sha256':'hash'})

    def test_publication_output_hash_drift_is_rejected(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as directory:
            output=Path(directory)/'output';output.write_text('before')
            record=binder.file_record(output);manifest=Path(directory)/'manifest.json'
            manifest.write_text(json.dumps(dict(status='complete',binary={'sha256':'binary'},context={'command':'assemble'},outputs=[record],inputs=[])))
            output.write_text('after')
            with self.assertRaisesRegex(ValueError,'Published revised output differs'):
                binder.marker(manifest,{'sha256':'binary'},'assemble')


if __name__=='__main__':unittest.main()
