"""Prepare the optional offline XLSX study guide from verified public TSVs."""
import os,sys,csv,gzip,json,itertools,textwrap
from pathlib import Path
from collections import defaultdict
from datetime import datetime
import xlsxwriter
from ref_store import read,verify,protect_outputs,PUBLIC
def load(pack,name):
    p=pack/name
    with (gzip.open(p,'rt',encoding='utf-8') if name.endswith('.gz') else p.open(encoding='utf-8')) as f:
        return list(csv.DictReader(f,delimiter='\t'))

def guide(pack,path):
    m=verify(pack);protect_outputs(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    w=xlsxwriter.Workbook(path,{'strings_to_formulas':False,'strings_to_urls':False})
    w.set_properties({'title':'人肺组织参考 v1.0 · 研究与验证','author':'Human Lung Reference','created':datetime(2026,12,17)})
    ink='#123F40';cool='#127568';orange='#A9501C'
    def fmt(col=ink,bg='#FFFFFF',size=11,align='left',bold=False,**extra):
        return w.add_format(dict(font_name='Microsoft YaHei',font_size=size,font_color=col,bg_color=bg,
                              align=align,valign='vcenter',text_wrap=True,bold=bold,**extra))
    title=fmt('white',ink,16,bold=True,indent=1)
    note=fmt(ink,'#E7F4F0',11,indent=1)
    head=fmt('white',cool,11,bold=True,indent=1)
    styles={}
    for j,bg in enumerate(['#FFFFFF','#F0F6F5']):
        styles[j]={'text':fmt(bg=bg,indent=1),'hot':fmt(orange,bg,indent=1,bold=True),'num':fmt(ink,bg,11,'center',num_format='#,##0.0'),
                   'int':fmt(ink,bg,11,'center',num_format='#,##0'),'rate':fmt(ink,bg,11,'center',num_format='0.0%'),
                   'effect':fmt(ink,bg,11,'center',num_format='0.00000;[Red]-0.00000;0.00000'),
                   'link':fmt(cool,bg,11,'center',underline=True),'id':fmt(ink,bg,11,indent=1,bold=True)}
    def sheet(name,subtitle,columns,rows,color=cool,frozen=1):
        tab=w.add_worksheet(name);tab.hide_gridlines(2);tab.set_zoom(85);tab.set_tab_color(color)
        tab.set_landscape();tab.fit_to_pages(1,0);tab.repeat_rows(0,2);tab.set_margins(.25,.25,.35,.42)
        tab.set_footer('&L人肺组织单细胞参考 v1.0&R&P / &N')
        tab.merge_range(0,0,0,len(columns)-1,'  人肺组织单细胞参考    /    '+name,title)
        tab.merge_range(1,0,1,len(columns)-1,subtitle,note)
        tab.set_row(0,35);tab.set_row(1,35);tab.set_row(2,31)
        for k,(label,width,kind) in enumerate(columns):
            tab.set_column(k,k,width);tab.write_string(2,k,label,head)
        for i,row in enumerate(rows,3):
            assert len(row)==len(columns)
            lines=1
            for k,(value,(_,width,kind)) in enumerate(zip(row,columns)):
                z=styles[i%2]
                if value is None or str(value) in ('','unknown','nan'):
                    tab.write_blank(i,k,None,z['text']);continue
                if kind=='link':
                    url,label=value
                    if url:tab.write_url(i,k,url,z['link'],label)
                    else:tab.write_blank(i,k,None,z['text'])
                elif kind in ['int','num','rate','effect'] and '|' not in str(value):
                    try:tab.write_number(i,k,float(value),z[kind])
                    except ValueError:tab.write_string(i,k,str(value),z['text'])
                else:
                    s=str(value)
                    n=sum(2.22 if ord(ch)>255 else 1 for ch in s)
                    lines=max(lines,int(n/max(4,width-5))+1)
                    tab.write_string(i,k,s,z[kind])
            tab.set_row(i,min(175,max(27,lines*17+7)))
        tab.autofilter(2,0,len(rows)+2,len(columns)-1)
        tab.freeze_panes(3,frozen)
        return tab
    studies=load(pack,'studies.tsv')
    entries=read(pack/'registry.json')
    n=defaultdict(int);scenes=defaultdict(set)
    for r in entries:
        n[r['study']]+=1;scenes[r['study']].add(r['model'])
    scope=[
        ('01   健康身份','按年龄阶段分别映射','成人 36、胎肺 20、出生后未成年 20 个主要细分身份。外部一致性依赖年龄、技术和细胞类型。','公开外测'),
        ('02   发育','He、Sountoulidis、Quach、PedDev、Wang、BPD、Newborn','胎龄、妊娠周、出生后天数和年龄单位均按来源保留。芽尖、早期气道祖细胞和新生儿肌成纤维需复核。','逐类结果'),
        ('03   吸烟','首先限定人肺组织、疾病和肿瘤背景','当前吸烟、既往吸烟、是否曾吸烟、非吸烟者和从未吸烟分开解释。','暴露记录'),
        ('04   停烟','GSE173896 有 13 人记录月数。GSE302339 有 26 人记录戒烟年份。','无采样日期时不能由年份计算月数。横断面表达不能说明恢复过程。','暴露记录'),
        ('05   疾病','COPD、肺气肿、IPF、其他间质病、BPD 及感染','保留原始分类。癌旁与远癌组织只作场景和补充验证。','研究索引'),
        ('06   基因表','已发表方向和本地候选分列','逐项看原始来源、可检验人数和剔除任一供体后方向。','签名复核'),
        ('07   取材','仅原代人肺组织','拒绝刷检、灌洗液和培养样本。混合归档按组织和文库过滤。','筛选记录'),
        ('08   矩阵','按数据分支读取','同一供体的不同肺叶、嵌套亚集及测序池均不能充当独立供体。','表达索引')]
    sheet('使用指南',f"v{m['version']}  ·  {m['study_records']} 条研究记录  /  {m['entries']:,} 条定义  /  {m['profiles']:,} 条代表表达谱。仅含公开资料。表头可逐列筛选。",
       [('问题',23,'id'),('从哪里开始',50,'text'),('解释边界',78,'text'),('跳转',18,'link')],
       [[x,y,z,("internal:'"+s+"'!A1",s)] for x,y,z,s in scope],ink)
    sheet('研究索引','研究记录包括原始研究、图谱和二次分析。条目数含无实测表达的论文签名。蓝绿色为链接。',
        [('研究',22,'id'),('取材',24,'text'),('引用',23,'text'),('条目数',12,'int'),('场景',27,'text'),('纳入限制',66,'text'),('论文或项目',18,'link'),('数据',15,'link'),('题名',62,'text')],
        [[r['study'],r['site'],r['citation'],n[r['study']],', '.join(sorted(scenes[r['study']])),r['data_note'],(r['paper'],'论文 / 项目'),(r['data_url'],'数据入口'),r['title']] for r in studies])
    data=load(pack,'dataset_summary.tsv')
    sheet('表达索引','观测数含仅供审计和未定身份的记录。represented 为进入实测表达定义的观测数。按原始条目单位计，不能直接相加。',
        [('分支',29,'id'),('研究',20,'text'),('技术',20,'text'),('统计单位',20,'text'),('单位数',12,'int'),('样本数',12,'int'),('文库数',12,'int'),('观测数',15,'int'),
         ('represented',17,'int'),('基因数',13,'int'),('代表谱',12,'int'),('参考用途',22,'text')],
        [[r[k] for k in ['dataset','study','assay','unit_type','units','samples','libraries','observations','represented','gene_symbols','expression_profiles','role']] for r in data])
    if m.get('distribution') == PUBLIC:
        coverage=load(pack, 'clinical_coverage.tsv')
        sheet('暴露记录','按来源、取材和吸烟情况汇总。来源单位可跨分组重复，不能跨行相加为独立供体人数。',
            [('研究',24,'id'),('分支',26,'text'),('阶段',16,'text'),('技术',14,'text'),('原始分组',24,'text'),
             ('吸烟状态',24,'text'),('戒烟依据',31,'text'),('肿瘤背景',22,'text'),('单位',18,'text'),
             ('来源单位数',18,'int'),('样本数',15,'int'),('观测数',15,'int')],
            [[r[k] for k in ['study','dataset','stage','assay','condition','smoking','quit_basis','tumor',
                             'unit_type','source_units','samples','observations']] for r in coverage],orange)
    else:
        units=load(pack,'source_units.tsv.gz')
        with_smoke=[r for r in units if r['smoking'] not in ('','unknown') and r['unit_type'] in ['donor','source_group']]
        def order(r):
            return (r['quit_months']=='unknown',r['quit_year']=='unknown',r['cohort'],r['donor_id'])
        sheet('暴露记录','仅列有吸烟信息的供体或可辨认的来源组。空白为未知或不适用。组号没有独立个体保证。多研究的相同编号不一定代表同一个人。',
            [('队列内编号',30,'id'),('分支',26,'text'),('单位',18,'text'),('原始分组',20,'text'),('吸烟状态',24,'text'),('停烟月数',14,'int'),('戒烟年份',14,'int'),
             ('时间依据',29,'text'),('包年',13,'num'),('肿瘤背景',21,'text'),('严重度',24,'text'),('年龄',12,'num'),('单位',15,'text'),('性别',12,'text'),('取材部位',42,'text')],
            [[r[k] for k in ['unit','dataset','unit_type','condition','smoking','quit_months','quit_year','quit_basis','pack_years','tumor','severity','age','age_unit','sex','site']] for r in sorted(with_smoke,key=order)],orange)
    summary=load(pack,'external_summary.tsv')
    sheet('公开外测','已判定一致率以可比且已判定的观测为分母。召回以全部可比观测为分母。按独立队列和阶段分别查看。',
        [('数据集',21,'id'),('阶段',16,'text'),('层级',10,'text'),('总计',14,'int'),('可比',14,'int'),('已判定',14,'int'),('一致',14,'int'),
         ('已判定一致率',19,'rate'),('召回率',15,'rate'),('拒识率',15,'rate')],
        [[r[k] for k in ['dataset','stage','level','total','comparable','called','correct','precision','recall','rejection']] for r in summary if r['unit']=='Overall'])
    labels=load(pack,'external_labels.tsv')
    sheet('逐类结果','每行一个来源和身份。低召回、无判定、供体少或类型缺少直接对应时，复核组织背景及独立 marker。',
        [('数据集',21,'id'),('阶段',16,'text'),('层级',10,'text'),('身份',35,'text'),('单位数',12,'int'),('作者标注',16,'int'),('模型判定',16,'int'),('正确',14,'int'),
         ('被拒识',14,'int'),('已判定一致率',19,'rate'),('召回率',15,'rate')],
        [[r[k] for k in ['dataset','stage','level','label','donors','actual','called','correct','rejected','precision','recall']] for r in labels])
    results=load(pack,'smoking_transfer.tsv')+load(pack,'smoking_projected.tsv')
    sheet('签名复核','差值为每人平均签名分数的组间差。正值为同向。GSE302339 的身份由模型推断。exclude_model_genes 为排除身份基因的敏感性分析。',
        [('研究',21,'id'),('身份依据',17,'text'),('分组',35,'text'),('签名',43,'text'),('计算',26,'text'),('目标人数',14,'int'),('对照人数',14,'int'),
         ('分数差',14,'effect'),('留一最小',16,'effect'),('留一最大',16,'effect'),('每折同向',15,'text'),('条目 ID',28,'text')],
        [[r['dataset'],'模型' if 'setting' in r else '共识',r.get('cohort_arm','Healthy'),r['signature'],r.get('setting','all_features'),r['n_test'],r['n_ref'],
           r['delta'],r['min_leave_one'],r['max_leave_one'],'是' if r['positive_all_folds']=='True' else '否',r['id']] for r in results],orange)
    sheet('筛选记录','重点排除项与保留子集的理由。完整检索条件和候选清单见共享参考的 provenance 目录。',
       [('记录',24,'id'),('处理方式',29,'text'),('依据',88,'text'),('核查来源',18,'link')],
       [[x['record'],x['decision'],x['reason'],(x['evidence'],'原始记录')] for x in load(pack,'screening.tsv')],ink)
    w.close()
if __name__=='__main__':
    guide(Path(sys.argv[1]),Path(sys.argv[2]))
