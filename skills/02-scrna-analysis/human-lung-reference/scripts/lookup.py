"""Query tissue-only reference entries and sample support, without matrix dependencies."""
import argparse,csv,gzip,json,math
from ref_store import resolve,read,verify,digest,PUBLIC
SUPPORT=('stage','condition','site','smoking','assay','tumor','severity','donor_id','quit_year','quit_basis','unit_type','quit_min_months','quit_max_months')
def parse_args(p):
    p.add_argument('mode',nargs='?',default='all',choices=['all','model','study','cellclass','celltype','gene','state','id','search'])
    p.add_argument('term',nargs='?',default='')
    p.add_argument('--model','--scenario');p.add_argument('--study');p.add_argument('--celltype')
    p.add_argument('--cellclass');p.add_argument('--gene')
    p.add_argument('--grade',choices=['author','candidate','paper','atlas'])
    p.add_argument('--kind',choices=['state','subtype','transition','program'])
    for k in SUPPORT:
        p.add_argument('--'+k.replace('_','-'),type=float if k.endswith('_months') else str)
    p.add_argument('--reference');p.add_argument('--version')
def match(r,mode,term,models):
    q=term.strip().casefold()
    if not q:return mode=='all'
    if mode=='gene':return q in {g.casefold() for g in r['positive']+r['negative']}
    fields={'model':[r['model'],models[r['model']]],'study':[r['study'],r['dataset'],*r.get('accessions',[])],
        'cellclass':[r['cellclass']],'celltype':r['parents']+r['aliases']+[r['cellclass']],
        'state':[r['name'],r['original']]+r['aliases'],'id':[r['id']]}
    if mode=='search':
        return q in ' '.join(str(y) for v in [*fields.values(),r['positive'],r['negative'],[r['stage'],r['condition'],r['source']]] for y in v).casefold()
    if mode=='all':return True
    return any(q==x.casefold() or (mode in ('state','model') and q in x.casefold()) for x in fields[mode])
def support_filter(options):
    s={k:v for k,v in options.items() if k in SUPPORT and v is not None}
    for k in ('quit_min_months','quit_max_months'):
        if k in s and (not math.isfinite(s[k]) or s[k]<0):raise ValueError('quit months must be nonnegative')
    if s.get('quit_min_months',0)>s.get('quit_max_months',float('inf')):raise ValueError('invalid duration interval')
    return s
def supported(q,criteria):
    for k,v in criteria.items():
        if k in ('quit_min_months','quit_max_months'):
            try:x=float(q['quit_months'])
            except (TypeError,ValueError):return False
            if not math.isfinite(x) or (x<v if k=='quit_min_months' else x>v):return False
        elif k=='site':
            if v.casefold() not in q[k].casefold():return False
        elif str(v).casefold()!=q.get(k,'').casefold():return False
    return int(q['cells'])>0
def in_stage(r,s):
    return not s or r['stage']==s
def filter_rows(rows,models,options,access):
    s=support_filter(options)
    stage=s.pop('stage',None)
    for r in rows:
        if not in_stage(r,stage):continue
        if any(options.get(k) and not match(r,k,options[k],models) for k in ('study','celltype','cellclass','gene','model')):continue
        if any(options.get(k) and r[k]!=options[k] for k in ('grade','kind')):continue
        if s and not any(supported(q,s) for q in access(r['id'])):continue
        yield r
def check_support(manifest, criteria):
    if manifest.get('distribution') == PUBLIC and criteria.get('donor_id') is not None:
        raise ValueError('A local donor-level reference is required for donor_id')


def support_rows(pack,criteria=None):
    check_support(read(pack/'manifest.json'), criteria or {})
    with gzip.open(pack/'support.tsv.gz','rt',encoding='utf8') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if not criteria or supported(row,criteria):yield row
def choose(pack,args):
    verify(pack)
    m=read(pack/'models.json')
    rows=read(pack/'registry.json')
    selected=[r for r in rows if match(r,args.mode,args.term,m)]
    support={}
    crit=support_filter(vars(args))
    if set(crit)-{'stage'}:
        for q in support_rows(pack,crit):support.setdefault(q['id'],[]).append(q)
    return list(filter_rows(selected,m,vars(args),lambda k:support.get(k,[])))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);parse_args(p)
    p.add_argument('--support',action='store_true');p.add_argument('--limit',type=int,default=0)
    a=p.parse_args();pack=resolve(a.reference,a.version)
    if a.limit<0:p.error('limit must be nonnegative')
    if a.mode!='all' and not a.term:p.error('query term required')
    try:rows=choose(pack,a)
    except ValueError as e:p.error(str(e))
    hits=len(rows);rows=rows[:a.limit] if a.limit else rows
    if a.support:
        keyed={r['id']:r for r in rows}
        for r in rows:r['support']=[]
        for row in support_rows(pack,support_filter(vars(a))):
            if row['id'] in keyed:keyed[row['id']]['support'].append(row)
    print(json.dumps(dict(version=read(pack/'manifest.json')['version'],manifest_sha256=digest(pack/'manifest.json'),matches=hits,entries=rows),ensure_ascii=False,indent=2))
