"""Locate, pin and check a mouse lung reference. Uses only the Python standard library."""
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import socket

DEFAULT = '1.0'
BUILTIN = Path(__file__).resolve().parents[1] / 'references'
FULL_DIRS = ('raw', 'processed', 'provenance', 'sample_profiles', 'reconstructed', 'calibration')
PINS = {'manifest_sha256': 'manifest.json', 'checksums_sha256': 'SHA256SUMS',
        'matrices_sha256': 'matrices.tsv'}


def digest(f):
    with Path(f).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def read(p):
    text = Path(p).read_text(encoding='utf8')
    return text if str(p).endswith('.txt') else json.loads(text)


def config_path():
    """Keep separate bindings when a home directory is shared across servers."""
    host = socket.gethostname()
    if not re.fullmatch(r'[a-zA-Z0-9_.-]+', host) or host in ('.', '..'):
        raise ValueError('Invalid host name for reference configuration')
    home = Path(os.getenv('XDG_CONFIG_HOME') or '~/.config').expanduser()
    if not home.is_absolute():
        raise ValueError('XDG_CONFIG_HOME must be absolute')
    return home / 'mouse-lung-reference' / 'hosts' / (host + '.json')


def host_binding():
    cfg = config_path()
    try:
        conf = read(cfg)
    except FileNotFoundError:
        if cfg.is_symlink():
            raise
        return None
    if (not isinstance(conf, dict) or not isinstance(conf.get('path'), str)
            or not Path(conf['path']).is_absolute() or conf.get('host') != socket.gethostname()):
        raise ValueError(f'Invalid reference configuration: {cfg}')
    return conf


def matrix_paths(base):
    """Read the inventory without loading expression data or requiring h5py."""
    names = set()
    with (base / 'matrices.tsv').open(encoding='utf8', newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            name = row.get('path') or ''
            if (not re.fullmatch(r'(processed|sample_profiles)/[^/\\]+\.h5ad', name)
                    or name in names or not (base / name).is_file()):
                raise ValueError(f'Missing, invalid or duplicate reference matrix: {name}')
            names.add(name)
    if {p.split('/')[0] for p in names} != {'processed', 'sample_profiles'}:
        raise ValueError('Expected both single-cell and grouped matrices in matrices.tsv')
    return names


def binding(base):
    """Return the small, immutable descriptors checked on each configured lookup."""
    for name in FULL_DIRS:
        if not (base / name).is_dir():
            raise FileNotFoundError(f'Incomplete full reference: missing {base / name}')
    pins = {k: digest(base / name) for k, name in PINS.items()}
    return dict(schema=1, host=socket.gethostname(), path=str(base),
                version=read(base / 'manifest.json')['version'], **pins)


def resolve_info(reference=None, version=None):
    """Return (version directory, origin). Never ignore a broken selected source."""
    if version is not None:
        if (not isinstance(version, str) or not re.fullmatch(r'[a-zA-Z0-9_.-]+', version)
                or '..' in version or version in ('.', 'v')):
            raise ValueError('invalid version')
        version = version.removeprefix('v')
    if reference is not None:
        if not str(reference):
            raise ValueError('Empty reference path')
        hint, source = reference, 'argument'
    elif os.getenv('MOUSE_LUNG_REFERENCE_DIR'):
        hint, source = os.environ['MOUSE_LUNG_REFERENCE_DIR'], 'environment'
    else:
        conf = host_binding()
        hint, source = (conf['path'], 'config') if conf else (BUILTIN, 'builtin')
    base = Path(hint).expanduser().resolve()
    if source == 'config':
        try:
            if binding(base) != conf:
                raise ValueError('Version, path or pinned checksums changed')
            matrix_paths(base)
        except (OSError, ValueError, KeyError) as exc:
            raise ValueError(f'Configured full reference unavailable at {base}: {exc}. '
                             'Check the mount or run configure_reference.py set/unset.') from exc
    else:
        if base.name == 'manifest.json':
            base = base.parent
        if not (base / 'manifest.json').is_file():
            base = (base / ('v' + (version or DEFAULT))).resolve()
    if not (base / 'manifest.json').is_file():
        raise FileNotFoundError(f'No reference at {base}. Check the selected {source} path.')
    m = read(base / 'manifest.json')
    if m.get('schema') != 1 or m.get('species') != 'Mus musculus' or not m.get('version'):
        raise ValueError('Not a supported mouse lung pack')
    if version and m['version'] != version:
        raise ValueError(f'Expected {version}, found {m["version"]}')
    return base, source


def resolve(reference=None, version=None):
    return resolve_info(reference, version)[0]


def verify(base):
    m = read(base / 'manifest.json')
    required = {'registry.json', 'registry.tsv.gz', 'centroids.npz', 'centroids.tsv.gz', 'identity.npz',
                'calibration.tsv', 'subtypes.json', 'subtype_calibration.tsv', 'support.tsv.gz', 'markers.tsv.gz',
                'studies.tsv', 'models.json', 'taxonomy.tsv', 'transfer.tsv', 'sources.tsv', 'supplements.tsv'}
    if not required.issubset(m['files']):
        raise ValueError('Reference manifest missing required artifacts')
    for name, rec in m['files'].items():
        p = (base / name).resolve()
        if (not p.is_relative_to(base.resolve()) or not p.is_file()
                or p.stat().st_size != rec['bytes'] or digest(p) != rec['sha256']):
            raise ValueError('Reference integrity failure ' + name)
    return m


def protect_outputs(*paths):
    """Refuse writes through release roots and linked subdirectories, even without a host binding."""
    # Keep an offline mount point protected even if its release markers are inaccessible.
    # Explicitly selected packs and set/unset must also work when the binding is corrupt.
    try:
        conf = host_binding()
    except (OSError, ValueError):
        conf = None
    pinned = Path(conf['path']) if conf else None
    for path in paths:
        resolved = Path(path).resolve()
        for directory in (resolved, *resolved.parents):
            sealed = ((directory / 'manifest.json').is_file() and (directory / 'registry.json').is_file())
            full = ((directory / 'SHA256SUMS').is_file() and (directory / 'matrices.tsv').is_file())
            if directory in (BUILTIN, pinned) or sealed or full:
                raise ValueError(f'Read-only mouse lung reference: {directory}. Use a separate work directory.')


def dump(p, obj):
    p = Path(p)
    tmp = p.with_suffix('.writing')
    protect_outputs(p, tmp)
    p.parent.mkdir(exist_ok=True, parents=True)
    tmp.write_text(json.dumps(obj, allow_nan=False, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
    tmp.replace(p)
