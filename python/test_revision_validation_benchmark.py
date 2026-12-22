"""Biological benchmark input and access contracts without running inference on validation."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from revision_validation_benchmark import write_sirv_records,verify_access,verify_revised_method,verify_shared_inputs
from transcript_matching import Transcript,load_transcripts
from revision_simulate import sha


class BiologicalPreparationContracts(unittest.TestCase):
    def test_bare_free_flag_and_bonus_cannot_hide_extra_validation_points(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as temp:
            base=Path(temp);build=base/'build.json';build.write_text(json.dumps(dict(isolated_target=True,binary_sha256='fixture',source_sha256={})))
            args=['--lambda','64','--guided-factors','0','--noise-model','graph-walk','--identify-noise','graph-walk']
            method=dict(build_record=dict(path=str(build),sha256=sha(build)),executable=dict(sha256='fixture'),
                solve_args=args,build_extra=[],quant_lambda=64,quant_prior='g0')
            verify_revised_method(method)
            for extra in [['--include-free'],['--include-free=true'],['--annotation-bonus','0']]:
                with self.assertRaisesRegex(ValueError,'single frozen g0'):
                    verify_revised_method(dict(method,solve_args=args+extra))

    def test_shared_metadata_and_dependencies_are_freshly_verified(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as temp:
            path=Path(temp)/'package';path.write_text('old')
            record=dict(path=str(path),sha256=sha(path),bytes=path.stat().st_size)
            config=dict(dependencies={'package':record},libraries={'library':{'alignment_record':record}})
            self.assertEqual(len(verify_shared_inputs(config)),1)
            path.write_text('new')
            with self.assertRaisesRegex(ValueError,'shared input or dependency changed'):verify_shared_inputs(config)

    def test_explicit_gene_hierarchy_preserves_opposite_strand_transcripts(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as temp:
            path=Path(temp)/'sirv.gtf'
            models={'a':Transcript('SIRV1','+',((0,20),(40,80))),'b':Transcript('SIRV1','-',((5,25),(50,90)))}
            write_sirv_records(path,models)
            self.assertEqual(load_transcripts(path),models)
            gene=next(line for line in path.read_text().splitlines() if '\tgene\t' in line)
            self.assertEqual(gene.split('\t')[6],'.')

    def test_template_and_missing_registered_seed_are_rejected_before_execution(self):
        with self.assertRaisesRegex(ValueError,'Finalize revised settings'):
            verify_access(Path('unused'),{'status':'template'}, {})
        with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as temp:
            protocol=Path(temp)/'p.json'
            protocol.write_text(json.dumps(dict(sirv_withholding={'seeds':[1729,2718,31415]},datasets={'h1':{},'endoderm':{}})))
            config=dict(status='frozen_candidate',methods={'marlin_revised':{'executable':{}}},
                        protocol={'path':str(protocol),'sha256':sha(protocol)},regimes={'complete':{}})
            with self.assertRaisesRegex(ValueError,'Every registered seed and method'):
                verify_access(Path('unused'),config,{})


if __name__=='__main__':unittest.main()
