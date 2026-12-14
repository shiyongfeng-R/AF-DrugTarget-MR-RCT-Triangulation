#!/usr/bin/env python3
"""Europe PMC abstract + open-access full-text check for a list of Scopus row_ids. usage: scopus_fulltext_check.py out.json ID [ID...]"""
import sys,json,re,pickle,urllib.request,urllib.parse,time
D='/workspace/review-ehj-af-mr-rct/stage21_v31/search_audit/'
def get(url,tries=3):
    for k in range(tries):
        try: return urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=40).read().decode('utf8','replace')
        except Exception as e:
            if k==tries-1: return None
            time.sleep(2)
rep=pickle.load(open(D+'_scopus_dedup_stage.pkl','rb'))['rep'].set_index('row_id')
out={}
for rid in sys.argv[2:]:
    r=rep.loc[rid]; pmid=r.pmid_all.split('|')[0]; doi=r.doi_all.split('|')[0]
    q=('EXT_ID:%s AND SRC:MED'%pmid) if pmid else ('DOI:"%s"'%doi)
    rec=dict(id=rid,q=q,pmcid=None,af_n=0,ctx=[],ft_len=0)
    s=get('https://www.ebi.ac.uk/europepmc/webservices/rest/search?query='+urllib.parse.quote(q)+'&format=json&resultType=core')
    try: x=json.loads(s)['resultList']['result']
    except Exception: x=[]
    if x:
        x=x[0]; rec.update(epmc_title=x.get('title'),epmc_abs=re.sub('<[^>]+>',' ',x.get('abstractText','') or ''),authors=x.get('authorString'),journal=(x.get('journalInfo') or {}).get('journal',{}).get('title'),pmid=x.get('pmid',''),pubtype='; '.join((x.get('pubTypeList') or {}).get('pubType',[])),pmcid=x.get('pmcid'),year=x.get('pubYear'))
        if x.get('pmcid') and x.get('inEPMC')=='Y':
            f=get('https://www.ebi.ac.uk/europepmc/webservices/rest/%s/fullTextXML'%x['pmcid'])
            if f:
                t=re.sub(r'\s+',' ',re.sub('<[^>]+>',' ',f)); rec['ft_len']=len(t)
                ms=list(re.finditer(r'atrial fibrillation|\bAF\b|atrial flutter',t)); rec['af_n']=len(ms)
                rec['ctx']=[t[max(0,m.start()-150):m.end()+200] for m in ms[:8]]
    out[rid]=rec
json.dump(out,open(sys.argv[1],'w'),ensure_ascii=False,indent=0)
print(len(out),sum(1 for v in out.values() if v['ft_len']),'with full text')
