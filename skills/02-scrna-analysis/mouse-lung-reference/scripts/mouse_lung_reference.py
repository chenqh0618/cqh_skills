"""Public, read-only Python interface for versioned mouse lung reference data.

The catalogue and support rows use only the standard library. The matrix reader
imports NumPy on demand. Cell-by-cell projection is provided by map_reference.py.
"""
from pathlib import Path
import csv
import gzip
import json
from ref_store import digest,read,resolve,verify
from lookup import match

class MouseLungReference:
    def __init__(self,reference=None,version=None):
        self.path=resolve(reference,version)
        self.manifest=verify(self.path)
        self.version=self.manifest['version']
        self.manifest_sha256=digest(self.path/'manifest.json')
        self.models=read(self.path/'models.json')
        self.entries={r['id']:r for r in read(self.path/'registry.json')}
        self._support=None

    def support(self,key):
        if key not in self.entries:raise KeyError(key)
        if self._support is None:
            self._support={k:[] for k in self.entries}
            with gzip.open(self.path/'support.tsv.gz','rt',encoding='utf8') as stream:
                for r in csv.DictReader(stream,delimiter='\t'):
                    for field in ('cells','blocks'):r[field]=int(r[field])
                    self._support[r['id']].append(r)
        return self._support[key]

    def query(self,term='',*,model=None,study=None,celltype=None,cellclass=None,kind=None,grade=None,gene=None,arm=None,time=None):
        """Return study-specific dictionaries. Model, study, time and arm are separate fields."""
        for r in self.entries.values():
            if term and not match(r,'search',term,self.models):continue
            if any(value and not match(r,mode,value,self.models) for mode,value in
                   [('model',model),('study',study),('celltype',celltype),('cellclass',cellclass),('gene',gene)]):continue
            if (grade and r['grade']!=grade) or (kind and r['kind']!=kind):continue
            if (arm or time) and not any((not arm or q['arm']==arm) and (not time or q['time']==time) for q in self.support(r['id'])):continue
            yield r

    def matrix(self,ids=None,genes=None,field='means'):
        """Return requested IDs, present gene symbols and a profiles × genes matrix, preserving order.

        A signature without a profile or a gene outside the compact universe raises
        KeyError. An unmeasured gene for a particular profile remains NaN.
        """
        import numpy as np
        if field not in {'means','variance','detection','standardized'}:raise ValueError('Unknown profile field')
        with np.load(self.path/'centroids.npz',allow_pickle=False) as d:
            row={v:i for i,v in enumerate(d['ids'])};col={v:i for i,v in enumerate(d['genes'])}
            if isinstance(ids,str) or isinstance(genes,str):raise TypeError('Pass lists of IDs and genes')
            ids=list(ids) if ids is not None else list(row)
            genes=list(genes) if genes is not None else list(col)
            i=[row[k] for k in ids];j=[col[k] for k in genes]
            return ids,genes,d[field][np.ix_(i,j)]
