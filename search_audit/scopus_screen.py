#!/usr/bin/env python3
"""Screening + audit CSV for Scopus exports. Run after scopus_dedup.py. Deterministic. Manual-read decisions are the OVERRIDES dict below (every record not overridden follows the logged rule cascade)."""
import pandas as pd, re, json, pickle, collections
D='/workspace/review-ehj-af-mr-rct/stage21_v31/search_audit/'
d=pickle.load(open(D+'_scopus_dedup_stage.pkl','rb')); S=d['S']; rep=d['rep']; raw=d['raw']; steps=d['steps']
bc=pd.read_pickle(D+'_bc_flags.pkl').set_index('row_id')   # flags for Scopus-unique B/C clusters
INC,BORD,EXC='INCLUDE-CANDIDATE','BORDERLINE','EXCLUDE'
OV={
# ---- Stream A (MR) full-abstract / full-text reads
'S00134':(INC,'A-MR: SGLT2i (SLC5A2) MR with AF as an analysed outcome (PMC full text: AF CI 0.30-2.19, null); Chen L et al., J Int Med Res 2024; PMID 39216017. AF absent from abstract (index keyword only), hence missed by PubMed/WoS tiab searches.'),
'S00067':(INC,'A-MR: proteome-wide cis-pQTL MR of cardio-cerebral diseases; 8 AF protein targets (PMC/PLoS One full text); PMID 38820305. Same tier as already-included proteome-wide MRs (MR-112/117/047).'),
'S00196':(INC,'A-MR: IL-1Ra (IL-1 pathway) MR with AF among 5 CVD outcomes (full text); Front Endocrinol 2023. Same class as included IL-1/IL-6 MRs (MR-148/051); instrument = genome-wide IL-1Ra variants (check cis-restriction at extraction).'),
'S00028':(BORD,'A-MR: genetically proxied cancer-targeted drugs, AF outcome analysed (ERBB2 inhibition OR 0.59; overall AF OR 1.10 per full text); oncology drug classes are outside the review pre-specified classes -> editor decision; PMID 39762845.'),
'S00091':(BORD,'A-MR: PTGIR scRNA-seq + MR for AF (target-gene MR, not a marketed drug class); PMID 41292196.'),
'S00022':(BORD,'A-MR: metformin-target MR on cardiometabolic outcomes (index keyword AF; AF absent from abstract). Full text could not be retrieved in this run -> UNVERIFIED whether AF analysed; PMID 37734206.'),
'S00154':(BORD,'A-MR: GIPR agonist MR on cardiometabolic diseases (index keyword AF; AF absent from abstract). Full text not retrieved -> UNVERIFIED; DOI 10.1186/s13098-025-01744-2.'),
'S00126':(BORD,'A-MR: uric-acid / CKM drug-target MR (index keyword AF). Full text not retrieved -> UNVERIFIED; DOI 10.1016/j.ahjo.2025.100587.'),
'S00020':(BORD,'A-MR: multivariate GWAS of insulin resistance + drug-target MR (index keyword AF). Full text not retrieved -> UNVERIFIED; PMID 41249132.'),
'S00173':(BORD,'A-MR: intestinal anti-inflammatory drug targets and CVD (no abstract in Scopus; index keyword AF). Full text not retrieved -> UNVERIFIED; DOI 10.1016/j.jpha.2025.101403.'),
'S00146':(BORD,'A-MR: thyroid function trait MR (J Geriatr Cardiol 2022); trait not drug-target; review already carries one thyroid-trait MR (MR-129) -> default exclude unless thyroid traits are applied consistently.'),
'S00135':(BORD,'A-MR: natriuretic-peptide (NPPA/NPPB) MR for AF/HF (Europace 2020); biomarker/trait exposure -> default exclude.'),
'S00133':(EXC,'A-MR: CRP biomarker MR for AF (not a drug-target instrument).'),
'S00149':(EXC,'A-MR: systematic review of MR of antihypertensive drugs (secondary source); its AF primary studies (Nazarzadeh 2021, Levin 2021) are already included (MR-140/143).'),
'S00090':(EXC,'A-MR: multi-omics target discovery; AF appears only as one PheWAS output of IL6 eQTL (full text) - not an AF drug-target MR.'),
# ---- Stream B/C trials: abstract read
'S06474':(INC,'C-RCT: colchicine vs placebo, post-CABG POAF, double-blind, n=216 (108/108), POAF 14.8% vs 30.6%; Tehran Univ Med J 2014. Not in PubMed/WoS pool (no PMID).'),
'S08248':(INC,'C-RCT: metoprolol vs no drug after CABG, open randomised, n=200, arrhythmias 11 vs 24/100 (AF 30/35); Arq Bras Cardiol 2004; PMID 14978593.'),
'S08507':(INC,'C-RCT: IV verapamil vs placebo after lung resection, n=199, AF 8% vs 15% (NS); Ann Thorac Surg 1996; PMID 8607661. POAF stratum; thoracic (review already includes diltiazem thoracic surgery 2000).'),
'S08550':(INC,'C-RCT: nadolol vs placebo after CABG, double-blind, n=148 randomised (141 analysed); AF/flutter 12% vs 22% (NS), SVT requiring intervention 9% vs 42%; Am J Cardiol 1987; PMID 3498356. Primary outcome is SVT (AF/flutter reported separately).'),
'S00910':(BORD,'B-RCT: dapagliflozin vs placebo, PAF with HFpEF, n=120 (110 analysed), 12 months; PAF recurrence rate/frequency/duration reported; Chin J Clin Med 2025 (no PMID). Recurrent-AF stratum; primary endpoint KCCQ-TSS; AF recurrence count not verified from abstract.'),
'S02702':(BORD,'C-RCT?: colchicine 0.5 mg vs none in 224 CAD pts at high AF risk (FIND-AF), randomised sub-groups, 6-month AF incidence 21.0% vs 25.5% (NS) overall; Kardiologija v Belarusi 2025 (no PMID). Design described as prospective study with randomisation inside strata -> confirm at full text.'),
'S06062':(BORD,'C-RCT (PRUF, 1 of 3 duplicate Russian reports S06062/S06019/S05527): verapamil vs propafenone vs sotalol vs no AAD after PVI, n=243 open-label randomised, recurrent AF/atrial tachyarrhythmia; verapamil (CCB) and sotalol arms in scope; control = no drug.'),
'S06019':(BORD,'C-RCT (PRUF, duplicate report of S06062): see S06062.'),
'S05527':(BORD,'C-RCT (PRUF, duplicate report of S06062): see S06062.'),
'S08346':(BORD,'C-RCT: quinidine / verapamil / amiodarone / digoxin vs control after cardioversion of post-surgical AF, n=265, sinus rhythm at 1 y 43% (verapamil) vs 20% (control); Kardiol Pol 1992; PMID 1434328. Multi-arm, only verapamil arm in scope.'),
'S08312':(BORD,'C-RCT: diltiazem vs nitroglycerin after CABG, n=211 randomised (119 followed), AF 4.8% vs 18.6%; Int J Angiol 1997; comparator is active (nitroglycerin), AF secondary outcome and large attrition.'),
'S08675':(BORD,'C-RCT: oral verapamil vs no drug after CABG, n=100 (91 analysed), supraventricular tachyarrhythmia (AF/flutter/PSVT) 8/44 vs 5/47 (NS); Int J Cardiol 1985; PMID 3899951. Composite SVT outcome; N exactly 100 enrolled.'),
'S06970':(BORD,'C-RCT sub-analysis: CAPRAF (candesartan vs placebo before cardioversion), n=171; NT-proBNP analysis (AF relapse n=89); Int J Cardiol 2009; PMID 18201783. ARB class is Raveendra-covered; the parent CAPRAF report is not in the Raveendra 249 list -> check.'),
'S07872':(EXC,'C-RCT: betaxolol vs metoprolol POAF n=590 - same-class head-to-head (excluded by protocol rule).'),
'S00740':(EXC,'B: semaglutide and post-ablation recurrence, n=437, NON-randomised (patient preference) cohort.'),
'S07120':(EXC,'C: ADVANCE trial subgroup analysis of patients with baseline AF; AF is a baseline stratum, not an outcome of the drug.'),
'S06555':(EXC,'C-RCT: rosuvastatin after cardioversion, n=53 (<100).'),
'S08609':(EXC,'C-RCT: oral verapamil POAF after CABG, n=20 (<100).'),
'S08324':(EXC,'C-RCT: nifedipine+metoprolol perioperative, n=70 (<100).'),
'S04718':(EXC,'C-RCT: metoprolol during rewarming, n=43 (<100; sensitivity-only like LEAF).'),
'S00511':(EXC,'B-RCT: LOSE-AF weight-loss intervention (non-drug).'),
'S00414':(EXC,'B: meta-analysis of dapagliflozin and AF/AFL prevention (secondary source) - reference list to be cross-checked against included SGLT2i trials.'),
}
METAFLAG_NOTE='Meta-analysis/systematic review = secondary source, not a primary eligible record; title flagged for reference-list cross-check.'
def decide(r):
    rid=r.row_id
    if rid in OV: return OV[rid]
    if r.stream=='A':
        if r['Document Type']=='Review': return EXC,'A-MR: narrative/systematic review or commentary, not a primary drug-target MR of AF.'
        return EXC,'A-MR: read title+abstract+keywords; no drug-target (cis) MR with AF as analysed outcome (non-drug trait/biomarker/observational/other-disease target; AF only an index keyword).'
    b=bc.loc[rid] if rid in bc.index else None
    if b is None: return EXC,'not evaluated'
    if r['Document Type'] in ('Book chapter','Short survey','Conference review','Note','Editorial',''): return EXC,'R1 document type not eligible ('+r['Document Type']+')'
    if not b.af_ta: return EXC,'R2 AF/flutter not mentioned in title or abstract (AF only as Scopus index/author keyword) -> AF not a reported outcome in abstract'
    if not (b.rct or b.meta): return EXC,'R3 no randomised/trial/meta-analysis design signal in title or abstract (observational, experimental, review)'
    if b.strict_meta: return EXC,'R5 '+METAFLAG_NOTE
    if b.meta and not b.rct: return EXC,'R5 meta-analysis/systematic review (secondary source); not primary'
    if r['Document Type']=='Review': return EXC,'R4 narrative review/commentary (Document Type=Review, no meta-analytic method)'
    if not b.drug_ta: return EXC,'R6 no in-scope drug class/BP-target term in title or abstract'
    if not b.strict_trial:
        return EXC,'R7 AF present but no AF-prevention/recurrence outcome context (treatment of established AF, rate/rhythm control, mechanistic or other-disease trial) or no abstract'
    # strict_trial survivors: manual title+abstract read
    t=r.Title.lower(); n=b.n_extract
    if re.search(r'review|reappraisal|update|perspective|current|pharmacotherapy|therapy of|status',t): return EXC,'R8 manual read: narrative review / overview (not a primary trial)'
    if 0<n<100: return EXC,'R8 manual read: randomised/clinical study but N<100 (extracted n=%d)'%n
    if re.search(r'conversion|cardioversion|rate control|ibutilide|flecainide|amiodarone|dronedarone|digoxin|propafenone|rhythm control|heart rate',t): return EXC,'R8 manual read: treatment of established AF / antiarrhythmic-drug comparison, outside prevention strata or drug scope'
    return EXC,'R8 manual read of title+abstract: not an in-scope AF-prevention RCT of a listed drug class (comparator/outcome/design/drug outside criteria)'
# ---- assemble per-raw-row log
S=S.copy()
first=S.groupby('cluster').row_id.transform('first')
S['cluster_rep']=first; S['is_rep']=S.row_id==first
rep2=rep.reset_index().set_index('row_id')
rows=[]
for _,r in S.iterrows():
    rp=rep2.loc[r.cluster_rep]
    out=dict(row_id=r.row_id,eid=r.EID,query=r['query'],cluster_rep_row=r.cluster_rep,stream_of_cluster=rp.stream,queries_in_cluster=rp.queries,
             year=r.Year,document_type=r['Document Type'],title=r.Title,authors=r.Authors,journal=r['Source title'],doi=r.DOI,pmid=r['PubMed ID'])
    if not r.is_rep:
        out.update(step1_within_scopus='DUPLICATE (merged into %s)'%r.cluster_rep,step2_captured_elsewhere='',step2_match_keys='',final_status='within-Scopus duplicate',decision='',reason='')
    else:
        rr=rp.copy(); rr['row_id']=r.row_id; rr['stream']=rp.stream
        if rp.captured:
            out.update(step1_within_scopus='unique',step2_captured_elsewhere=rp.captured_by,step2_match_keys=rp.match_keys,final_status='already captured (%s)'%rp.captured_by,decision='ALREADY-CAPTURED',reason='dedup: matched our PubMed/WoS/EPMC/CENTRAL/CT.gov/included record (not re-screened)'+(' [in included list]' if 'INCLUDED-LIST' in rp.captured_by else ''))
        else:
            rr2=r.copy(); rr2['stream']=rp.stream
            dec,why=decide(rr2)
            out.update(step1_within_scopus='unique',step2_captured_elsewhere='',step2_match_keys='',final_status='TRULY SCOPUS-UNIQUE',decision=dec,reason=why)
    rows.append(out)
L=pd.DataFrame(rows)
L.to_csv(D+'scopus_dedup_and_screening_audit.csv',index=False,encoding='utf-8-sig')
# ---- counts
cnt={}
cnt['raw']=raw; cnt['dedup_steps(before,after)']={k:list(v) for k,v in steps.items()}
rp=rep.copy()
cnt['unique_by_stream']=rp.stream.value_counts().sort_index().to_dict()
cnt['captured_by_stream']=rp[rp.captured].stream.value_counts().sort_index().to_dict()
cnt['truly_unique_by_stream']=rp[~rp.captured].stream.value_counts().sort_index().to_dict()
srcs=collections.Counter()
for v in rp[rp.captured].captured_by: 
    for s in v.split('; '): srcs[s]+=1
cnt['captured_any_source']=dict(srcs)
cnt['captured_only_WoS']=int((rp.captured_by=='WoS').sum())
cnt['captured_in_PubMed_EPMC_CENTRAL_CTgov']=int(rp.captured_by.map(lambda v: any(s in v for s in ['PubMed','EuropePMC','CENTRAL','ClinicalTrials.gov'])).sum())
cnt['captured_in_included_list']=int(rp.captured_by.str.contains('INCLUDED-LIST').sum())
U=L[L.final_status=='TRULY SCOPUS-UNIQUE']
cnt['decisions_truly_unique']=U.decision.value_counts().to_dict()
cnt['decisions_by_stream']={s:U[U.stream_of_cluster==s].decision.value_counts().to_dict() for s in 'ABC'}
cnt['reason_codes']=U.reason.str.extract(r'^(R\d|A-MR|C-RCT|B-RCT|B:|C:|C-RCT\?|B-RCT\?)')[0].fillna('other').value_counts().to_dict()
json.dump(cnt,open(D+'scopus_dedup_counts.json','w'),indent=1,ensure_ascii=False)
L[L.decision.isin([INC,BORD])].to_csv(D+'scopus_new_candidates_for_review.csv',index=False,encoding='utf-8-sig')
print(json.dumps(cnt,indent=1,ensure_ascii=False)); print(len(L))
