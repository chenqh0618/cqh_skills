"""Host bindings and release write protection. No network, real config or large matrices required."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
from ref_store import BUILTIN, config_path, digest, protect_outputs, resolve, resolve_info
from fetch_sources import fetch


def example(root):
    """Small stand-ins for inventory tests only. Raw H5AD inputs are not derived matrices."""
    def write(name, text):
        file = root / name
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text(text, encoding='utf8')
        return digest(file)

    raw = write('raw/Study/raw.h5ad', 'input')
    supplement = write('provenance/literature/table.tsv', 'table')
    write('reconstructed/labels.tsv', 'labels')
    write('calibration/predictions.tsv', 'predictions')
    matrices = ['processed/test.h5ad', 'sample_profiles/test.h5ad']
    for name in matrices:
        write(name, 'matrix')
    write('matrices.tsv', 'path\n' + '\n'.join(matrices) + '\n')
    manifest = json.loads((BUILTIN / 'v1.0/manifest.json').read_text())
    for name in manifest['files']:
        text = name
        if name == 'sources.tsv':
            text = f'study\tfilename\tsha256\nStudy\traw.h5ad\t{raw}\n'
        if name == 'supplements.tsv':
            text = f'url\tsha256\nhttps://example.org/table.tsv\t{supplement}\n'
        manifest['files'][name] = dict(sha256=write(name, text), bytes=len(text.encode()))
    write('manifest.json', json.dumps(manifest))
    write('SHA256SUMS', ''.join(f'{digest(p)}  {p.relative_to(root).as_posix()}\n'
                                for p in sorted(root.rglob('*')) if p.is_file()))


class ConfigurationTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.full = self.root / 'mounted reference/v1.0'
        self.compact = BUILTIN / 'v1.0'
        self.enterContext(patch.dict(os.environ, XDG_CONFIG_HOME=str(self.root / 'config'),
                                     MOUSE_LUNG_REFERENCE_DIR=''))
        example(self.full)

    def cli(self, *args, error=False):
        run = subprocess.run([sys.executable, '-B', str(SCRIPTS / 'configure_reference.py'), *map(str, args)],
                             capture_output=True, text=True)
        if error:
            self.assertNotEqual(run.returncode, 0)
            return run.stderr
        self.assertEqual(run.returncode, 0, run.stderr)
        return json.loads(run.stdout)

    def test_precedence_and_host_isolation(self):
        self.assertEqual(self.cli('show')['source'], 'builtin')
        self.assertFalse(config_path().exists())
        link = self.root / 'link'
        link.symlink_to(self.full, target_is_directory=True)
        self.cli('set', link, '--version', 'v1.0')
        self.assertEqual(resolve_info(), (self.full, 'config'))
        self.assertEqual(self.cli('check', '--full')['single_cell'], 1)
        self.assertEqual(self.cli('show')['kind'], 'full')
        self.assertRaises(ValueError, resolve, None, '2.0')
        with patch('ref_store.socket.gethostname', return_value='other-host'):
            self.assertEqual(resolve_info(), (self.compact, 'builtin'))
        with patch.dict(os.environ, MOUSE_LUNG_REFERENCE_DIR=str(self.compact)):
            self.assertEqual(resolve_info(), (self.compact, 'environment'))
            self.assertEqual(resolve_info(link), (self.full, 'argument'))
        self.cli('unset')
        self.assertEqual(resolve(), self.compact)
        self.assertIn('full reference', self.cli('check', '--full', error=True))
        self.assertTrue(link.is_dir())

    def test_invalid_set_leaves_previous_binding_intact(self):
        self.cli('set', self.full.parent)
        saved = config_path().read_bytes()
        self.cli('set', self.compact, error=True)
        self.cli('set', self.full, '--version', '2.0', error=True)
        self.assertEqual(saved, config_path().read_bytes())
        self.full.rename(self.root / 'offline')
        self.assertRaises(ValueError, resolve)
        self.assertRaisesRegex(ValueError, 'Read-only', protect_outputs, self.full / 'new')
        self.assertEqual(resolve(self.compact), self.compact)
        self.cli('unset')
        self.assertEqual(resolve(), self.compact)

    def test_broken_or_changed_configuration_does_not_fall_back(self):
        self.cli('set', self.full / 'manifest.json')
        cfg = config_path()
        saved = cfg.read_text()
        for text in ('{', '{}', json.dumps(dict(json.loads(saved), host='another-host'))):
            cfg.write_text(text)
            self.assertRaises(ValueError, resolve)
        cfg.write_text(saved)
        for name in ('manifest.json', 'matrices.tsv', 'SHA256SUMS'):
            path = self.full / name
            original = path.read_bytes()
            path.write_bytes(original + b'\n')
            self.assertRaises(ValueError, resolve)
            path.write_bytes(original)
        (self.full / 'sample_profiles/test.h5ad').unlink()
        self.assertRaises(ValueError, resolve)

    def test_full_verification_and_inventory(self):
        self.cli('set', self.full, '--full')
        (self.full / 'processed/test.h5ad').write_bytes(b'other')
        self.assertIn('SHA-256 mismatch', self.cli('check', '--full', error=True))
        (self.full / 'extra').touch()
        self.assertIn('file list differs', self.cli('set', self.full, error=True))
        sums = self.full / 'SHA256SUMS'
        original = sums.read_text()
        for name in ('../outside', '/outside', 'manifest.json'):
            sums.write_text(original + 'a' * 64 + '  ' + name + '\n')
            self.assertIn('Invalid or duplicate', self.cli('set', self.full, error=True))

    def test_release_cannot_be_a_work_cache(self):
        link = self.root / 'linked'
        link.symlink_to(self.full, target_is_directory=True)
        self.assertRaisesRegex(ValueError, 'Read-only', protect_outputs, link / 'raw/test')
        self.assertRaisesRegex(ValueError, 'Read-only', protect_outputs, self.compact / 'new')
        self.assertRaisesRegex(ValueError, 'Read-only', fetch, link)
        cache, out = self.root / 'work', self.root / 'out'
        cache.mkdir()
        (cache / 'calibration').symlink_to(link / 'calibration', target_is_directory=True)
        for target in (link, cache):
            result = subprocess.run([sys.executable, '-B', str(SCRIPTS / 'build_reference.py'),
                                     '--cache', target, '--out', out, '--stage', 'compile'],
                                    capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('Read-only', result.stderr)
            self.assertFalse(out.exists())
        protect_outputs(cache / 'local', out)
        self.assertFalse((self.full / 'raw/test').exists())


if __name__ == '__main__':
    unittest.main()
