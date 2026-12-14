#!/usr/bin/env python3
"""Rule flags for Scopus-unique B/C clusters (run after scopus_dedup.py, before scopus_screen.py)."""
import pandas as pd,re,pickle
D='/workspace/review-ehj-af-mr-rct/stage21_v31/search_audit/'
rep=pickle.load(open(D+'_scopus_dedup_stage.pkl','rb'))['rep']
u=rep[(~rep.captured)&(~rep.queries.str.contains('A'))].copy()
TA=u.Title+' . '+u.Abstract; KW=u['Author Keywords']+' ; '+u['Index Keywords']
u['af_ta']=TA.str.contains(r'atrial fibrillation|atrial flutter|atrial arrhythm|\bAF\b|\bAFib\b|\bPOAF\b',case=False,regex=True)
u['af_title']=u.Title.str.contains(r'atrial|\bAF\b|arrhythm|fibrillation|flutter',case=False,regex=True)
txt=TA+' '+KW
u['rct']=txt.str.contains(r'randomi[sz]ed|randomly|placebo|double[- ]blind|\bRCTs?\b|controlled trial',case=False,regex=True)&~TA.str.contains('mendelian',case=False)
u['meta']=txt.str.contains(r'meta-analy|systematic review|pooled analysis|network meta',case=False,regex=True)
DRUG=r'SGLT2|sodium[- ]glucose|gliflozin|GLP-1|glucagon-like|glutide|tirzepatide|exenatide|DPP-4|gliptin|ACE inhibitor|angiotensin|sartan|\bARBs?\b|ARNI|sacubitril|mineralocorticoid|spironolactone|eplerenone|finerenone|omega-3|n-3|fish oil|icosapent|eicosapentaenoic|statin|PCSK9|evolocumab|alirocumab|inclisiran|bempedoic|ezetimib|CETP|lipoprotein\(a\)|fibrate|tocilizumab|interleukin|canakinumab|anakinra|colchicine|allopurinol|febuxostat|urate|metformin|pioglitazone|thiazolidinedione|sulfonylurea|insulin|levothyroxine|thyroid|ivabradine|beta[- ]?blocker|metoprolol|bisoprolol|carvedilol|nebivolol|atenolol|calcium channel|amlodipine|verapamil|diltiazem|nifedipine|blood pressure|antihypertens'
u['drug_ta']=TA.str.contains(DRUG,case=False,regex=True)
u['outctx']=TA.str.contains(r'incident|new[- ]onset|incidence|occurrence|development of|prevent|prophyla|recurren|postoperative|post-operative|sinus rhythm|maintenance|reduc\w+ (?:the )?(?:risk|incidence|rate)|risk of',case=False,regex=True)
ab=u.Abstract.where(u.Abstract!='[No abstract available]','')
strict_rct=(u.Title+' '+ab).str.contains(r'randomi[sz]ed|randomly (?:assigned|allocated)|placebo|double[- ]blind|\bRCT\b',case=False,regex=True)&~TA.str.contains('mendelian',case=False)
meta_t=(u.Title+' '+ab).str.contains(r'meta-analy|systematic review|pooled analysis',case=False,regex=True)
prev=TA.str.contains(r'prevent|prophyla|incidence|new[- ]onset|recurren|maintenance of sinus|maintain sinus|postoperative|post-operative|after cardiac surgery|after (?:coronary|CABG)|\bPOAF\b|develop',case=False,regex=True)
isrev=u['Document Type']=='Review'
u['strict_trial']=strict_rct&u.af_ta&u.drug_ta&prev&~isrev&~meta_t&(ab.str.len()>200)
u['strict_meta']=meta_t&u.af_ta&u.drug_ta&u.af_title
def nn(a):
    m=re.findall(r'(?:n\s*=\s*|\b)(\d{2,5})\s*(?:patients|participants|subjects|individuals|adults|persons|cases|women|men)',a); m2=re.findall(r'\bn\s*=\s*(\d{2,5})',a)
    v=[int(x) for x in m+m2]; return max(v) if v else -1
u['n_extract']=ab.map(nn)
u.to_pickle(D+'_bc_flags.pkl')
print(len(u),int(u.strict_trial.sum()),int(u.strict_meta.sum()))
