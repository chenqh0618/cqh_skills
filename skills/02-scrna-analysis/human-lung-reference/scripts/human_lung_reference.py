"""Public, read-only Python interface for versioned human lung reference data.

The catalogue and support rows use only the standard library. The matrix reader
imports NumPy on demand. Cell-by-cell projection is provided by map_reference.py.
"""
from pathlib import Path
import csv
import gzip
import json
from ref_store import digest,read,resolve,verify,centroids
from lookup import match,filter_rows,check_support

class HumanLungReference:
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

    def query(self,term='',*,model=None,study=None,celltype=None,cellclass=None,kind=None,grade=None,
              gene=None,stage=None,condition=None,site=None,smoking=None,assay=None,tumor=None,severity=None,
              donor_id=None,quit_year=None,quit_basis=None,unit_type=None,quit_min_months=None,quit_max_months=None):
        """Sample filters must match within one support row. Profile values remain study-level."""
        options=locals().copy()
        check_support(self.manifest, options)
        rows=(r for r in self.entries.values() if not term or match(r,'search',term,self.models))
        yield from filter_rows(rows,self.models,options,self.support)

    def unit_frame(self,ids,genes,field='means',**conditions):
        from export_blocks import unit_frame
        return unit_frame(self.path,ids,genes,field,**conditions)

    def matrix(self,ids=None,genes=None,field='means'):
        """Return requested IDs, present gene symbols and a profiles × genes matrix, preserving order.

        A signature without a profile or a gene outside the compact universe raises
        KeyError. An unmeasured gene for a particular profile remains NaN.
        """
        import numpy as np
        if field not in {'means','variance','detection','standardized'}:raise ValueError('Unknown profile field')
        with centroids(self.path) as d:
            row={v:i for i,v in enumerate(d['ids'])};col={v:i for i,v in enumerate(d['genes'])}
            if isinstance(ids,str) or isinstance(genes,str):raise TypeError('Pass lists of IDs and genes')
            ids=list(ids) if ids is not None else list(row)
            genes=list(genes) if genes is not None else list(col)
            i=[row[k] for k in ids];j=[col[k] for k in genes]
            return ids,genes,d[field][np.ix_(i,j)]
