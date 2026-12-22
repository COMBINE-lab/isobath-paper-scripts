import json, os, tempfile, unittest
from pathlib import Path
from validation_gate import freeze, verify, authorize

class ValidationGateTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR'))
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        for name in ['Cargo.toml','Cargo.lock','python/pyproject.toml','python/uv.lock','crates/example/src/lib.rs']:
            p=self.root/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text('initial')
        self.protocol=self.root/'protocol.json'
        self.protocol.write_text(json.dumps(dict(role='locked_validation',datasets={'h1':{}},endpoints=['accuracy'])))
        self.config=self.root/'config.json';self.config.write_text('{"lambda":256}')
        self.binary=self.root/'marlin';self.binary.write_bytes(b'binary')
        self.record=self.root/'freeze.json'
        freeze(self.protocol,self.config,self.binary,self.root,self.record)

    def test_freeze_and_access_records_are_append_only(self):
        verify(self.record)
        access=self.root/'access.json'
        authorize(self.record,'h1',access)
        self.assertEqual(json.loads(access.read_text())['dataset'],'h1')
        with self.assertRaises(FileExistsError):authorize(self.record,'h1',access)
        with self.assertRaises(FileExistsError):freeze(self.protocol,self.config,self.binary,self.root,self.record)

    def test_new_or_modified_source_invalidates_freeze(self):
        (self.root/'crates/example/src/new.rs').write_text('new behavior')
        with self.assertRaisesRegex(ValueError,'source changed'):verify(self.record)
        (self.root/'crates/example/src/new.rs').unlink()
        (self.root/'crates/example/src/lib.rs').write_text('changed behavior')
        with self.assertRaisesRegex(ValueError,'source changed'):verify(self.record)

    def test_changed_configuration_and_unregistered_dataset_rejected(self):
        with self.assertRaisesRegex(ValueError,'not in this protocol'):authorize(self.record,'unregistered',self.root/'bad.json')
        self.config.write_text('{"lambda":128}')
        with self.assertRaisesRegex(ValueError,'config has changed'):authorize(self.record,'h1',self.root/'bad.json')
        self.assertFalse((self.root/'bad.json').exists())

    def test_python_environment_definition_and_lock_are_both_frozen(self):
        for name in ['python/pyproject.toml','python/uv.lock']:
            path=self.root/name;original=path.read_text();path.write_text('changed dependency definition')
            with self.assertRaisesRegex(ValueError,'source changed'):verify(self.record)
            path.write_text(original)
        verify(self.record)

if __name__=='__main__':unittest.main()
