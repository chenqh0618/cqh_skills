"""Bind this host to an existing full reference. No data are copied or downloaded."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import tempfile

from ref_store import (FULL_DIRS, binding, config_path, digest, matrix_paths, protect_outputs,
                       resolve_info, verify)


def full_inventory(base, manifest, *, hash_all=False):
    """Match the full checksum table to the release, compact model and study inventories."""
    checksums = {}
    for line in (base / 'SHA256SUMS').read_text(encoding='utf8').splitlines():
        sha, sep, name = line.partition('  ')
        if (not sep or not re.fullmatch('[0-9a-f]{64}', sha) or name in checksums
                or not name or Path(name).is_absolute() or '..' in Path(name).parts
                or str(Path(name)) != name or '\\' in name or name == 'SHA256SUMS'):
            raise ValueError(f'Invalid or duplicate checksum entry: {name}')
        checksums[name] = sha

    actual = set()
    for path in base.rglob('*'):
        if path.is_symlink() or not (path.is_file() or path.is_dir()):
            raise ValueError(f'Unexpected link or special file inside release: {path}')
        if path.is_file() and path != base / 'SHA256SUMS':
            actual.add(path.relative_to(base).as_posix())
    if actual != checksums.keys():
        raise ValueError(f'Full reference file list differs: {sorted(actual ^ checksums.keys())[:3]}')
    for part in FULL_DIRS:
        if not any(p.startswith(part + '/') for p in actual):
            raise ValueError(f'Incomplete full reference: {part}')
    matrices = matrix_paths(base)
    if matrices != {p for p in actual if p.startswith(('processed/', 'sample_profiles/')) and p.endswith('.h5ad')}:
        raise ValueError('Matrix inventory disagrees with installed H5AD files')

    expected = {name: meta['sha256'] for name, meta in manifest['files'].items()}
    for name in ('manifest.json', 'matrices.tsv'):
        expected[name] = digest(base / name)
    for name in ('sources.tsv', 'supplements.tsv'):
        with (base / name).open(encoding='utf8', newline='') as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                if row.get('storage')=='external':continue
                file = row['path']
                if file not in checksums or checksums[file] != row['sha256']:
                    raise ValueError(f'Unlisted or inconsistent input: {file}')
                expected[file] = row['sha256']
    for name, sha in expected.items():
        if checksums.get(name) != sha:
            raise ValueError(f'Inconsistent reference inventories: {name}')
    if hash_all:
        for name, sha in checksums.items():
            if digest(base / name) != sha:
                raise ValueError(f'SHA-256 mismatch: {name}')
    with (base / 'matrices.tsv').open(encoding='utf8', newline='') as stream:
        groups = [row['unit_type'] for row in csv.DictReader(stream, delimiter='\t') if row['branch']=='processed']
    return dict(files=len(checksums) + 1, processed=len(groups),
                single_cell=sum(unit!='meta_sample' for unit in groups), metacell=groups.count('meta_sample'),
                group_profiles=sum(p.startswith('sample_profiles/') for p in matrices),
                verified_checksums=len(checksums) if hash_all else len(manifest['files']))


def save(path, record):
    """Replace a binding only after validation succeeds."""
    protect_outputs(path)
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    tmp = tempfile.NamedTemporaryFile('w', encoding='utf8', dir=path.parent, delete=False)
    try:
        with tmp:
            json.dump(record, tmp, ensure_ascii=False, indent=2)
            tmp.write('\n')
        os.replace(tmp.name, path)
    finally:
        Path(tmp.name).unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    install = commands.add_parser('set', help='Register a local or mounted full release for this host')
    install.add_argument('reference', help='Full version directory, its manifest, or parent directory')
    show = commands.add_parser('show', help='Show the effective source without scanning large matrices')
    check = commands.add_parser('check', help='Verify the active pack or an explicit path')
    for sub in (show, check):
        sub.add_argument('--reference')
    for sub in (install, show, check):
        sub.add_argument('--version')
    for sub in (install, check):
        sub.add_argument('--full', action='store_true', help='Require a full installation and hash every listed file')
    commands.add_parser('unset', help='Remove only the current host binding, leaving data untouched')
    args = parser.parse_args()
    try:
        cfg = config_path()
        if args.command == 'unset':
            protect_outputs(cfg)
            cfg.unlink(missing_ok=True)
            print(json.dumps(dict(config=str(cfg), configured=False)))
            return
        base, source = resolve_info(args.reference, args.version)
        full = (base / 'SHA256SUMS').is_file() and (base / 'matrices.tsv').is_file()
        report = dict(config=str(cfg), reference=str(base), source=source,
                      kind='full' if full else 'compact', manifest_sha256=digest(base / 'manifest.json'))
        if args.command != 'show':
            manifest = verify(base)
            if args.command == 'set' or args.full:
                if not full:
                    raise ValueError('A full reference with SHA256SUMS and matrices.tsv is required')
                record = binding(base)
                report.update(full_inventory(base, manifest, hash_all=args.full))
                if record != binding(base):
                    raise ValueError('Reference descriptors changed during verification')
                if args.command == 'set':
                    save(cfg, record)
                    report['configured'] = True
                    report['environment_override'] = bool(os.getenv('HUMAN_LUNG_REFERENCE_DIR'))
            else:
                report['verified_checksums'] = len(manifest['files'])
        report['version'] = json.loads((base / 'manifest.json').read_text(encoding='utf8'))['version']
        print(json.dumps(report, ensure_ascii=False, indent=2))
    except (OSError, KeyError, ValueError, TypeError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
