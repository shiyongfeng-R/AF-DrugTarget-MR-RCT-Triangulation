#!/usr/bin/env python3
"""Scopus export de-duplication audit (stage21_v31, 13 Dec 2026). Deterministic; no network.
Inputs : search_audit/scopus_query{A_MR,B_RCT,C_SR}.csv (Scopus CSV exports) and our captured corpus (PubMed, WoS, EuropePMC, CENTRAL, CT.gov, included lists).
Outputs: search_audit/_scopus_dedup_stage.pkl  (consumed by scopus_screen.py)
"""
import pandas as pd, re, json, html, glob, os, difflib, collections, pickle
W='/workspace/review-ehj-af-mr-rct/'; D=W+'stage21_v31/search_audit/'; K=W+'work/'
def ntitle(t):
    t=html.unescape(str(t)); t=re.sub(r'<[^>]+>',' ',t).lower()
    t=re.sub(r'\[.*?\]\s*$','',t)            # trailing [translated] tags
    return re.sub(r'[^a-z0-9]','',t)
def ndoi(d):
    d=str(d).strip().lower()
    d=re.sub(r'^(https?://(dx\.)?doi\.org/|doi:\s*)','',d)
    return d
def npmid(p):
    p=str(p).strip(); return p if re.fullmatch(r'\d{5,9}',p) else ''
# ---------- Scopus ----------
frames=[]
for q,fn in (('A','scopus_queryA_MR.csv'),('B','scopus_queryB_RCT.csv'),('C','scopus_queryC_SR.csv')):
    df=pd.read_csv(D+fn,dtype=str,keep_default_na=False); df['query']=q; frames.append(df)
S=pd.concat(frames,ignore_index=True)
S['row_id']=['S%05d'%i for i in range(1,len(S)+1)]
S['doi_n']=S.DOI.map(ndoi); S['pmid_n']=S['PubMed ID'].map(npmid); S['title_n']=S.Title.map(ntitle)
S['year_i']=pd.to_numeric(S.Year,errors='coerce')
raw=collections.OrderedDict(); raw['raw_total']=len(S)
for q in 'ABC': raw['raw_'+q]=int((S['query']==q).sum())
# ---------- union-find within Scopus ----------
par=list(range(len(S)))
def find(x):
    while par[x]!=x: par[x]=par[par[x]]; x=par[x]
    return x
def union(a,b):
    a,b=find(a),find(b)
    if a!=b: par[max(a,b)]=min(a,b)
steps=collections.OrderedDict()
def link(keycol,minlen=0,label=''):
    seen={}; n0=len({find(i) for i in range(len(S))})
    for i,v in enumerate(S[keycol]):
        if not v or len(v)<minlen: continue
        if v in seen: union(i,seen[v])
        else: seen[v]=i
    n1=len({find(i) for i in range(len(S))}); steps[label]=(n0,n1)
link('EID',0,'1_EID'); link('doi_n',0,'2_DOI'); link('pmid_n',0,'3_PMID')
# title key: require same normalised title AND (|year diff|<=1) AND no conflicting DOI
seen={}; n0=len({find(i) for i in range(len(S))}); conflicts=0
for i,(t,y,d) in enumerate(zip(S.title_n,S.year_i,S.doi_n)):
    if len(t)<25: continue
    hit=None
    for j in seen.get(t,[]):
        yj=S.year_i[j]; dj=S.doi_n[j]
        if (pd.isna(y) or pd.isna(yj) or abs(y-yj)<=1):
            if d and dj and d!=dj: conflicts+=1; continue
            hit=j;break
    if hit is not None: union(i,hit)
    else: seen.setdefault(t,[]).append(i)
n1=len({find(i) for i in range(len(S))}); steps['4_normalised_title(+/-1y,no DOI conflict)']=(n0,n1)
S['cluster']=[find(i) for i in range(len(S))]
cl=S.groupby('cluster')
raw['within_scopus_unique']=int(S.cluster.nunique())
raw['cross_query_clusters']=int((cl['query'].nunique()>1).sum())
raw['cluster_sizes>1']=int((cl.size()>1).sum())
raw['title_key_DOI_conflicts_not_merged']=conflicts
# representative = first row (A>B>C order retained by concat), queries list
rep=S.drop_duplicates('cluster',keep='first').set_index('cluster')
rep['queries']=cl['query'].agg(lambda s:''.join(sorted(set(s))))
rep['eids']=cl['EID'].agg(lambda s:'; '.join(s))
rep['n_rows']=cl.size()
# combine identifiers across cluster
rep['doi_all']=cl['doi_n'].agg(lambda s:'|'.join(sorted({x for x in s if x})))
rep['pmid_all']=cl['pmid_n'].agg(lambda s:'|'.join(sorted({x for x in s if x})))
# stream = first query in A,B,C order
rep['stream']=rep['queries'].map(lambda q:q[0])
# ---------- captured corpus ----------
corp=[]   # dict(source,id,pmid,doi,title,year)
def add(source,pmid,doi,title,year,idv=''):
    corp.append(dict(source=source,pmid=npmid(pmid),doi=ndoi(doi),title_n=ntitle(title),year=pd.to_numeric(year,errors='coerce'),id=str(idv),title=str(title)))
a=pd.read_csv(K+'refs_pubmed_wos_all_tracks_merged.csv',dtype=str,keep_default_na=False)
for _,r in a.iterrows():
    for src in r.databases.split('+'): add(src,r.pmid,r.doi,r.title,r.year,r.pmid or r.wos_id)
for fn,src in (('refs_rct_raw.csv','PubMed'),('refs_mr_raw.csv','PubMed')):
    b=pd.read_csv(W+fn,dtype=str,keep_default_na=False)
    for _,r in b.iterrows(): add(src,r.pmid,r.doi,r.title,r.year,r.pmid)
j=json.load(open(D+'intensive_bp_raw_hits.json'))
for r in j['pubmed_records']: add('PubMed(BP-search)',r.get('pmid'),r.get('doi',''),r.get('title',''),r.get('year',''),r.get('pmid'))
for r in j['europepmc_records']: add('EuropePMC',r.get('pmid'),r.get('doi',''),r.get('title',''),r.get('year',''),r.get('id'))
nct_set=set()
for r in j['ctgov_records']: add('ClinicalTrials.gov','','',r.get('title',''),'',r.get('nct')); nct_set.add(r.get('nct'))
cg=pd.read_csv(K+'s6_ctgov_log.csv',dtype=str,keep_default_na=False)
for _,r in cg.iterrows(): add('ClinicalTrials.gov','','',r.trial,'',r.nct); nct_set.add(r.nct)
for r in json.load(open(D+'central_88_parsed.json')):
    add('CENTRAL','','',r['title'],str(r.get('citation','')).split(',')[1].strip() if ',' in str(r.get('citation','')) else '',r.get('registry_id') or r['n'])
    if r.get('registry_id'): nct_set.add(r['registry_id'])
cen=pd.read_csv(D+'central_88_screening_decisions.csv',dtype=str,keep_default_na=False)
for _,r in cen.iterrows():
    if r.pmid: add('CENTRAL',r.pmid,'',r.title,'',r.pmid)
for fn in ('03_MR终筛纳入清单_定稿.csv','05_RCT更新终筛纳入清单.csv','06_RCT未覆盖药类纳入清单.csv'):
    b=pd.read_csv(W+fn,dtype=str,keep_default_na=False)
    for _,r in b.iterrows(): add('INCLUDED-LIST',r.get('pmid',''),r.get('doi',''),r.get('title',r.get('trial_name','')),r.get('year',''),r.get('pmid',''))
for _,r in pd.read_csv(W+'raveendra_2026/raveendra_249_trials.csv',dtype=str,keep_default_na=False).iterrows():
    if r.nct and r.nct!='NA': nct_set.add(r.nct)
C=pd.DataFrame(corp)
C=C[(C.title_n.str.len()>0)|(C.pmid!='')|(C.doi!='')]
idx_pmid=collections.defaultdict(set); idx_doi=collections.defaultdict(set); idx_t=collections.defaultdict(set); idx_blk=collections.defaultdict(list)
for i,r in C.iterrows():
    if r.pmid: idx_pmid[r.pmid].add(r.source)
    if r.doi: idx_doi[r.doi].add(r.source)
    if len(r.title_n)>=25: idx_t[r.title_n].add(r.source); idx_blk[r.title_n[:40]].append((r.title_n,r.source))
def srcnorm(s): return 'PubMed' if s.startswith('PubMed') else s
def match(r):
    out=set(); how=set()
    for p in r.pmid_all.split('|'):
        if p and p in idx_pmid: out|={srcnorm(s) for s in idx_pmid[p]}; how.add('PMID')
    for d in r.doi_all.split('|'):
        if d and d in idx_doi: out|={srcnorm(s) for s in idx_doi[d]}; how.add('DOI')
    t=r.title_n
    if len(t)>=25 and t in idx_t: out|={srcnorm(s) for s in idx_t[t]}; how.add('title')
    elif len(t)>=40:
        for tn,s in idx_blk.get(t[:40],[]):
            if difflib.SequenceMatcher(None,t,tn).ratio()>=0.95: out.add(srcnorm(s)); how.add('title-fuzzy')
    # NCT in scopus abstract
    for n in re.findall(r'NCT\d{8}',r.Abstract+' '+r.Title):
        if n in nct_set: out.add('ClinicalTrials.gov'); how.add('NCT')
    return '; '.join(sorted(out)),'+'.join(sorted(how))
res=rep.apply(match,axis=1,result_type='expand'); rep['captured_by']=res[0]; rep['match_keys']=res[1]
rep['captured']=rep.captured_by!=''
pickle.dump(dict(S=S,rep=rep,raw=raw,steps=steps),open(D+'_scopus_dedup_stage.pkl','wb'))
print(json.dumps(raw,indent=1)); print(steps)
print('captured',int(rep.captured.sum()),'unique-uncaptured',int((~rep.captured).sum()))
print(pd.crosstab(rep.stream,rep.captured))
print('corpus by source',C.source.value_counts().to_dict())
print('capture sources',rep[rep.captured].captured_by.value_counts().head(12).to_dict())

