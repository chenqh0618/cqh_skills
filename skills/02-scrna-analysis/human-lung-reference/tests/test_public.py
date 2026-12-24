"""The public release must stay usable without individual clinical or expression files."""
import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from human_lung_reference import HumanLungReference
from ref_store import PUBLIC, EXTRA_FIELDS

PACK = ROOT / 'references' / 'v1.0'


@unittest.skipUnless(json.loads((PACK / 'manifest.json').read_text()).get('distribution') == PUBLIC,
                     'public aggregate release only')
class PublicRelease(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref = HumanLungReference(PACK)

    def test_support_is_aggregated(self):
        excluded = {'adams_donors.tsv', 'watanabe_lung.tsv', 'sample_index.tsv.gz',
                    'training_blocks.tsv.gz', 'source_units.tsv.gz'}
        self.assertFalse(excluded & {f.name for f in PACK.iterdir()})
        with gzip.open(PACK / 'support.tsv.gz', 'rt') as stream:
            reader = csv.DictReader(stream, delimiter='\t')
            self.assertEqual(set(reader.fieldnames), set(
                'id dataset study stage condition site assay method enrichment unit_type tumor '
                'smoking quit_months quit_basis quit_year severity role cells blocks'.split()))
            self.assertTrue(any(int(row['blocks']) > 1 for row in reader))
        with self.assertRaisesRegex(ValueError, 'donor_id'):
            list(self.ref.query(donor_id='test'))

    def test_export_reassembles_all_fields(self):
        ids = [r['id'] for r in self.ref.query(celltype='AT2', stage='adult') if r['has_profile']][:2]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'profile.npz'
            subprocess.run([sys.executable, '-B', str(ROOT / 'scripts/export_reference.py'),
                            'id', ids[0], '--format', 'npz', '--out', str(path),
                            '--reference', str(PACK)], check=True)
            with np.load(path, allow_pickle=False) as export:
                self.assertEqual(export['ids'].tolist(), ids[:1])
                for field in ('means', *EXTRA_FIELDS):
                    _, genes, x = self.ref.matrix(ids, ['SFTPC', 'AGER'], field=field)
                    cols = [export['genes'].tolist().index(g) for g in genes]
                    np.testing.assert_equal(export[field][:, cols], x[:1])


if __name__ == '__main__':
    unittest.main()
