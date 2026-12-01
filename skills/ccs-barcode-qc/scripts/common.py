"""Load the project profile and resolve the upstream evidence used by this run."""
from functools import cached_property, lru_cache
import csv
import gzip
import hashlib
import json
import os
import subprocess
from pathlib import Path


def read_json(path):
    return json.loads(Path(path).read_text())


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for part in iter(lambda: stream.read(4 << 20), b''):
            h.update(part)
    return h.hexdigest()


def check(test, message):
    if not test:
        raise ValueError(message)


def rows(path):
    path = Path(path)
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def json_out(path, data):
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + '\n')
    os.replace(tmp, path)


class Profile:
    def __init__(self, config):
        self.config = Path(config).resolve()
        self.cfg = read_json(self.config)
        self.project = (self.config.parent / self.cfg['project']).resolve()
        self.unit = (self.config.parent / self.cfg['unit']).resolve()
        self.units = {}
        for key, value in self.cfg['upstream'].items():
            if '/' in value or Path(value).is_absolute():
                self.units[key] = (self.project / value).resolve()
            else:
                res = subprocess.check_output(['python3', '.project/units.py', 'path', value],
                                              cwd=self.project, text=True)
                self.units[key] = (self.project / res.strip()).resolve()
        self.evidence = self.units['evidence']
        self.adapted = 'sample_reference_manifest' in self.cfg
        self._ref_index = None
        self.libs = read_json(self.evidence / 'config/input_manifest.json')['libraries']
        self.active = read_json(self.evidence / 'config/active_runs.json')['libraries']
        check(self.libs.keys() == self.active.keys(), 'Library manifests disagree')
        self.tables = self.unit / 'outputs/tables'
        self.figures = self.unit / 'outputs/figures'
        self.validation = self.unit / 'outputs/validation'
        self.cache = self.unit / 'work/qc'
        for directory in (self.tables, self.figures, self.validation, self.cache, self.unit/'reports'):
            directory.mkdir(parents=True, exist_ok=True)

    def run_dir(self, lib):
        entry = self.active[lib]
        run = self.evidence / entry['output_dir']
        receipt = read_json(self.evidence / entry['validation'])
        manifest = read_json(run / 'run_manifest.json')
        check(manifest['status'] == 'complete' and receipt['status'] == 'passed'
              and manifest['signature'] == receipt['run_signature'], f'{lib}: incomplete evidence')
        return run

    def call_dir(self, lib):
        if not self.adapted:
            return self.run_dir(lib)
        path=self.unit/self.cfg.get('sample_reference_runs','outputs/runs')/lib
        done=read_json(path/'recall.done.json')
        prep=path/'reference.done.json'
        check(done['stamp']['reference']==digest(prep) and read_json(prep)['stamp']['source_signature']==
              read_json(self.run_dir(lib)/'run_manifest.json')['signature'], f'{lib}: stale adapted evidence')
        return path

    @lru_cache(maxsize=None)
    def analysis_interval(self, lib, original=False):
        """Historical evidence without a recorded interval used the entire reference."""
        n = len(self.reference(lib))
        if self.adapted and not original:
            stamp = read_json(self.call_dir(lib) / 'reference.done.json')['stamp']
        else:
            stamp = read_json(self.run_dir(lib) / 'run_manifest.json')['config']
        value = stamp.get('analysis_interval', [1, n])
        check(isinstance(value,list) and len(value)==2 and all(type(i) is int for i in value)
              and 1<=value[0]<=value[1]<=n, f'{lib}: invalid recorded analysis interval')
        return tuple(value)

    @cached_property
    def revised_calls(self):
        return self.adapted or any(self.analysis_interval(lib)!=(1,len(self.reference(lib))) for lib in self.libs)

    def sample_references(self,lib):
        old=self.reference(lib)
        if not self.adapted:
            return {s:old for s in self.libs[lib]['samples']}
        if self._ref_index is None:
            index=self.unit/self.cfg['sample_reference_manifest']
            self._ref_index={}
            for row in rows(index):
                key=(row['library'],row['sample'])
                check(key not in self._ref_index,'Duplicate sample reference')
                fasta=index.parent/row['fasta']
                check(digest(fasta)==row['sha256'],f'Changed FASTA {key}')
                lines=fasta.read_text().splitlines()
                check(lines[0].split()[0]=='>'+row['target'] and row['target']==self.libs[key[0]]['target'].upper(),
                      f'Reference target mismatch {key}')
                self._ref_index[key]=(''.join(lines[1:]),row)
            check(set(self._ref_index)=={(k,s) for k,m in self.libs.items() for s in m['samples']},'Incomplete FASTA index')
        result={}
        for s in self.libs[lib]['samples']:
            seq,row=self._ref_index[lib,s]
            check(len(seq)==len(old) and set(seq)<=set('ACGT') and
                  sum(a!=b for a,b in zip(seq,old))==int(row['n_changes']),f'{lib}/{s}: incompatible reference')
            result[s]=seq
        return result

    def reference(self, lib):
        manifest = read_json(self.run_dir(lib) / 'run_manifest.json')
        target = self.libs[lib]['target'].upper()
        fasta = self.evidence / self.cfg['references'][target]
        check(digest(fasta) == manifest['reference_and_whitelist'][0]['sha256'], f'{lib}: reference mismatch')
        lines = fasta.read_text().splitlines()
        check(sum(line.startswith('>') for line in lines) == 1, f'{fasta}: expected one FASTA record')
        return ''.join(lines[1:]).upper()
