"""Run or resume a configured HMF barcode quality assessment."""
import argparse
import fcntl
import os
from pathlib import Path
import platform
import subprocess
import sys

import matplotlib
import numpy
import pandas

from common import Profile, check, digest, json_out, read_json


def execute(p):
    scripts=Path(__file__).resolve().parent
    bam_python=p.project/p.cfg['bam_python']
    logs=p.unit/'logs'
    logs.mkdir(exist_ok=True)
    (p.validation/'delivery.json').unlink(missing_ok=True)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    stages=[('raw_qc',bam_python),('mapped_lengths',bam_python),('events',sys.executable),('summarize',sys.executable),
                         ('distribution_tables',sys.executable),('hotspot_counts',sys.executable),
                         ('hotspot_tables',sys.executable),('figures',sys.executable),
                         ('distribution_figures',sys.executable)]
    if p.adapted: stages.append(('reference_qc',sys.executable))
    stages.append(('report',sys.executable))
    for stage,python in stages:
        print(stage,flush=True)
        with open(logs/(stage+'.log'),'a') as log:
            result=subprocess.run([str(python),'-B',str(scripts/(stage+'.py')),str(p.config)],
                                  env=env,stdout=log,stderr=subprocess.STDOUT)
        check(result.returncode==0,f'{stage} failed; see {logs/(stage+".log")}')
    libraries={}
    for lib,m in p.libs.items():
        run=p.run_dir(lib)
        manifest=read_json(run/'run_manifest.json')
        libraries[lib]=dict(raw_bam=read_json(p.cache/(lib+'.raw.json'))['stamp'],
                            **read_json(p.cache/lib/'receipt.json'),run_signature=manifest['signature'],
                            consensus=manifest['config']['consensus'])
    json_out(p.validation/'provenance.json',dict(config=p.cfg,config_sha256=digest(p.config),
             runtime=dict(python=platform.python_version(),executable=sys.executable,numpy=numpy.__version__,
                          pandas=pandas.__version__,matplotlib=matplotlib.__version__,bam_python=str(bam_python)),
             implementation={f.name:digest(f) for f in sorted(scripts.iterdir()) if f.suffix in ('.py','.js')},libraries=libraries))
    from verify import run
    run(p)
    print(p.unit/'reports/results.html',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',required=True,type=Path)
    args=parser.parse_args()
    p=Profile(args.config)
    with open(p.cache/'run.lock','a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        execute(p)
