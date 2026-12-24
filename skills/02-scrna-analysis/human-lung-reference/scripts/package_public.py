"""Build a donor-free aggregate edition from a verified v1.0 compact reference."""
import argparse
import gzip
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from ref_store import PUBLIC, EXTRA_FIELDS, digest, protect_outputs, verify
from validate_reference import audit

SOURCE_SHA = '72ee561e28f99e2120fa3bf5d93b9b21d5d03aa88a75d691b567861d5b537c0d'
# Copy only named aggregate results, model parameters and catalogues.
COPY = """
R_versions.txt calibration.tsv clinical_coverage.tsv dataset_summary.tsv exclusions.tsv
external_labels.tsv external_summary.tsv fingerprint_genes.txt heldout_markers.tsv
identity.npz identity_fetal.npz identity_pediatric.npz label_crosswalk.tsv.gz
markers.tsv.gz models.json python_versions.txt registry.json registry.tsv.gz
screening.tsv secondary_labels.tsv secondary_summary.tsv smoking_projected.tsv
smoking_transfer.tsv source_labels.tsv sources.tsv studies.tsv subtype_calibration.tsv
subtypes.json supplements.tsv taxonomy.tsv transfer.tsv
""".split()
GROUP = """
id dataset study stage condition site assay method enrichment unit_type tumor
smoking quit_months quit_basis quit_year severity role
""".split()


def package(source, dest):
    source, dest = source.resolve(), dest.resolve()
    protect_outputs(dest)
    if dest.exists():
        raise FileExistsError(dest)
    if digest(source / 'manifest.json') != SOURCE_SHA:
        raise ValueError('Expected the original v1.0 release, not a modified or aggregate dataset')
    if (source / 'matrices.tsv').exists():
        raise ValueError('Use the compact source folder. Do not package a full store.')
    report = audit(source)
    manifest = verify(source)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as temp:
        out = Path(temp) / 'pack'
        out.mkdir()
        for name in COPY:
            shutil.copyfile(source / name, out / name)
        shutil.copyfile(Path(__file__).resolve().parents[1] / 'references/NOTICE.md', out / 'NOTICE.txt')

        def read(name):
            return pd.read_table(source / name, dtype=str, keep_default_na=False)

        # Group only by dimensions supported by the public query interface. Do not
        # expose unit IDs, free clinical text, or join keys across definitions.
        support = read('support.tsv.gz')
        support['cells'] = support.cells.astype('int64')
        groups = support.groupby(GROUP, sort=True, as_index=False).agg(
            cells=('cells', 'sum'), blocks=('id', 'size'))
        with gzip.GzipFile(filename=str(out / 'support.tsv.gz'), mode='wb', mtime=0) as stream:
            groups.to_csv(stream, sep='\t', index=False)
        read('contrasts.tsv').drop(columns=['test_units', 'reference_units']).to_csv(
            out / 'contrasts.tsv', sep='\t', index=False)
        frozen = read('frozen_models.tsv')
        frozen[frozen.file != 'training_blocks.tsv.gz'].to_csv(
            out / 'frozen_models.tsv', sep='\t', index=False)
        training = read('training_blocks.tsv.gz')
        training.groupby(['stage', 'study']).uid.nunique().rename('units').to_csv(
            out / 'training_summary.tsv', sep='\t')

        # Split by field, never by donor or cell. The axes and every value retain
        # the original dtype. The R matrix remains a single gzip stream.
        with np.load(source / 'centroids.npz', allow_pickle=False) as z:
            np.savez_compressed(out / 'centroids.npz', **{k: z[k] for k in ('genes', 'ids', 'means')})
            for k in EXTRA_FIELDS:
                np.savez_compressed(out / f'centroids_{k}.npz', **{k: z[k]})
        with gzip.open(source / 'centroids.tsv.gz', 'rb') as src, gzip.GzipFile(
                str(out / 'centroids.tsv.gz'), 'wb', compresslevel=9, mtime=0) as dst:
            shutil.copyfileobj(src, dst, 1024 * 1024)
        manifest.update(distribution=PUBLIC, source_manifest_sha256=SOURCE_SHA,
                        training_units=report['training_units'], duration_donors=report['duration_donors'],
                        files={p.name: dict(bytes=p.stat().st_size, sha256=digest(p))
                               for p in sorted(out.iterdir())})
        (out / 'manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2)+'\n')
        verify(out)
        if dest.exists():
            raise FileExistsError(dest)
        out.rename(dest)
    print(dest, digest(dest / 'manifest.json'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    package(args.source, args.out)
