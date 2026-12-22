"""Locked independent simulation methods require an unchanged freeze and explicit access record."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from revision_simulation_benchmark import file_record,require_access
from validation_gate import freeze, authorize


class SimulationAccessContracts(unittest.TestCase):
    def test_provenance_cache_detects_replaced_or_edited_file(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'mutable';path.write_text('old')
            first=file_record(path);path.write_text('new')
            self.assertNotEqual(first['sha256'],file_record(path)['sha256'])
            path.unlink();path.write_text('replacement')
            self.assertEqual(file_record(path)['bytes'],11)

    def test_development_is_available_but_locked_requires_matching_access(self):
        with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as temp:
            root=Path(temp)
            for name in ['Cargo.toml','Cargo.lock','python/pyproject.toml','python/uv.lock']:
                p=root/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text('fixture')
            protocol=root/'protocol.json'
            protocol.write_text(json.dumps(dict(role='locked_validation',datasets={'dev':{'role':'development'},'locked':{'role':'locked_validation'}},endpoints=['fixture'])))
            config=root/'config.json';config.write_text('{}')
            binary=root/'binary';binary.write_text('fixture')
            frozen=root/'freeze.json';record=root/'access.json'
            self.assertIsNone(require_access(protocol,'dev',None))
            with self.assertRaisesRegex(ValueError,'requires an existing'):require_access(protocol,'locked',None)
            freeze(protocol,config,binary,root,frozen)
            authorize(frozen,'locked',record)
            self.assertEqual(require_access(protocol,'locked',record)['path'],str(record))
            config.write_text('{"changed":true}')
            with self.assertRaisesRegex(ValueError,'config has changed'):require_access(protocol,'locked',record)


if __name__=='__main__':unittest.main()
