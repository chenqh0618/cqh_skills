"""Offline reference queries by model, paper, cell identity, program, ID or marker."""
import argparse,csv,gzip,json,sys
from ref_store import resolve,read,verify

def parse_args(p):
    p.add_argument('mode',nargs='?',default='all',choices=['all','model','study','cellclass','celltype','gene','state','id','search'])
    p.add_argument('term',nargs='?',default='')
    p.add_argument('--model');p.add_argument('--study');p.add_argument('--celltype')
    p.add_argument('--grade',choices=['author','candidate','paper','atlas'])
    p.add_argument('--kind',choices=['state','subtype','transition','program'])
    p.add_argument('--arm',help='Exact source arm with observed cell support')
    p.add_argument('--time',help='Exact source time with observed cell support')
    p.add_argument('--reference');p.add_argument('--version')

def match(r,mode,term,models):
    q=term.strip().casefold()
    if not q:return mode=='all'
    if mode=='gene':return q in {g.casefold() for g in r['positive']+r['negative']}
    fields={'model':[r['model'],models[r['model']]],'study':[r['study'],r['dataset']],
        'cellclass':[r['cellclass']],'celltype':r['parents']+r['aliases']+[r['cellclass']],
        'state':[r['name'],r['original']]+r['aliases'],'id':[r['id']]}
    if mode=='search':
        return q in ' '.join(str(y) for v in [*fields.values(),r['positive'],r['negative']] for y in v).casefold()
    if mode=='all':return True
    return any(q==x.casefold() or (mode in ('state','model') and q in x.casefold()) for x in fields[mode])

def choose(pack,args):
    verify(pack)
    m=read(pack/'models.json')
    rows=read(pack/'registry.json')
    selected=[r for r in rows if match(r,args.mode,args.term,m) and
        all(not getattr(args,k) or match(r,k,getattr(args,k),m) for k in ('celltype','model','study'))
        and (not args.grade or r['grade']==args.grade) and (not args.kind or r['kind']==args.kind)]
    if args.arm or args.time:
        with gzip.open(pack/'support.tsv.gz','rt',encoding='utf8') as f:
            keep={r['id'] for r in csv.DictReader(f,delimiter='\t') if
                  (not args.arm or args.arm.casefold()==r['arm'].casefold()) and
                  (not args.time or args.time.casefold()==r['time'].casefold()) and int(r['cells'])>0}
        selected=[r for r in selected if r['id'] in keep]
    return selected

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);parse_args(p)
    p.add_argument('--support',action='store_true');p.add_argument('--limit',type=int,default=0)
    a=p.parse_args();pack=resolve(a.reference,a.version);rows=choose(pack,a)
    if a.limit<0:p.error('limit must be nonnegative')
    hits=len(rows);rows=rows[:a.limit] if a.limit else rows
    if a.support:
        keyed={r['id']:r for r in rows}
        for r in rows:r['support']=[]
        with gzip.open(pack/'support.tsv.gz','rt') as f:
            for row in csv.DictReader(f,delimiter='\t'):
                if row['id'] in keyed:keyed[row['id']]['support'].append(row)
    print(json.dumps(dict(version=read(pack/'manifest.json')['version'],matches=hits,entries=rows),ensure_ascii=False,indent=2))
