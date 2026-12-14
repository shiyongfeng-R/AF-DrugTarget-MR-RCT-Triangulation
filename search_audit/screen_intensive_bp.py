#!/usr/bin/env python3
"""Rule-based title/abstract screening of the dedicated intensive-BP RCT search + manual adjudication of the target-trial list.
Single reviewer (v3.0 Step 1); all 'rule' decisions are flagged for human duplicate verification."""
import json, re, csv, os
H = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(H, "intensive_bp_raw_hits.json")))
ACUTE = re.compile(r"stroke|hemorrh|haemorrh|thrombectomy|thromboly|endovascular|septic|shock|sepsis|surgery|surgical|operative|anesthe|anaesthe|critically|intensive care|\bICU\b|bypass|vasopressor|cardiac arrest|resuscitat|hemodialysis|haemodialysis|pregnan|eclampsia|child|pediatric|paediatric|neonat|traumatic brain|subarachnoid|delirium|aneurysm|emergency department", re.I)
NONPRIMARY_PT = re.compile(r"Review|Meta-Analysis|Editorial|Comment|Letter|News|Practice Guideline|Guideline", re.I)
NONPRIMARY_TI = re.compile(r"protocol|rationale and design|design and rationale|meta-analys|systematic review|baseline characteristics|baseline data", re.I)
# Target-trial list: randomised comparison of BP TARGETS (intensive vs standard), adults, chronic outpatient setting, follow-up >= 6 months.
TRIALS = {
 "SPRINT": dict(rx=r"\bSPRINT\b|Systolic Blood Pressure Intervention Trial|NCT01206062", primary_pmid="26551272", af_pmid="32362229", status="INCLUDED (primary pool): incident AF on study ECGs, PMID 32362229"),
 "ACCORD-BP": dict(rx=r"ACCORD|NCT00000620", primary_pmid="20228401", af_pmid="26476086", status="INCLUDED (primary pool): incident AF on study ECGs, PMID 26476086 / PMC5055733"),
 "STEP": dict(rx=r"\bSTEP\b.*(elderly|older)|Strategy of Blood Pressure Intervention|NCT03015311", primary_pmid="34491661", af_pmid="34491661", status="INCLUDED (primary pool): AF = component of primary composite, reported separately (NEJM 2021 full text). 6-year extension (PMID 41105077) not used: after trial end BOTH arms received intensive treatment (no randomised contrast)"),
 "Cardio-Sis": dict(rx=r"Cardio-?Sis", primary_pmid="19683638", af_pmid="19683638", status="INCLUDED (primary pool): new-onset AF on ECG reported (Lancet 2009 full text)"),
 "ESPRIT": dict(rx=r"\bESPRIT\b|NCT04030234|less than 120 mm Hg versus less than 140", primary_pmid="38945140", af_pmid="", status="ELIGIBLE, AF NOT IDENTIFIED: abstract (PMID 38945140) + CT.gov NCT04030234 (no posted results; AF not a registered outcome) checked; Lancet full text/supplement NOT accessed (paywalled; not on box)"),
 "BPROAD": dict(rx=r"BPROAD|NCT03808311|Blood Pressure Control Target in Diabetes", primary_pmid="39555827", af_pmid="", status="ELIGIBLE, AF NOT IDENTIFIED: abstract (PMID 39555827) + CT.gov NCT03808311 (no posted results; AF not a registered outcome) checked; NEJM full text/supplement NOT accessed (paywalled; not on box)"),
 "SPS3": dict(rx=r"SPS3|Secondary Prevention of Small Subcortical Strokes", primary_pmid="", af_pmid="", status="BP-target trial in lacunar-stroke survivors; AF not identified in title/abstract (query B); full text not checked"),
 "HOT": dict(rx=r"\bHOT\b|Hypertension Optimal Treatment", primary_pmid="", af_pmid="", status="Diastolic-target trial (1998); AF not identified in title/abstract; full text not checked"),
 "JATOS": dict(rx=r"JATOS", primary_pmid="", af_pmid="", status="SBP-target trial (Japan); AF not identified in title/abstract; full text not checked"),
 "VALISH": dict(rx=r"VALISH|valsartan in elderly isolated systolic", primary_pmid="", af_pmid="", status="SBP-target trial (Japan); AF not identified in title/abstract; full text not checked"),
 "AASK/MDRD/REIN-2": dict(rx=r"\bAASK\b|African American Study of Kidney|\bMDRD\b|Modification of Diet in Renal|REIN-2", primary_pmid="", af_pmid="", status="CKD BP-target trials; AF not identified in title/abstract; full text not checked"),
 "INFINITY": dict(rx=r"INFINITY|NCT01650402", primary_pmid="", af_pmid="", status="Ambulatory-SBP target trial (n=199); AF not identified in title/abstract"),
 "SMAC-AF": dict(rx=r"SMAC-AF|NCT00438113|Aggressive Blood Pressure Control on the Recurrence", primary_pmid="28228428", af_pmid="28228428", status="NEW RECORD - SECONDARY (recurrent AF after ablation; aggressive vs standard BP target): outside primary incident-AF question; candidate for recurrent-AF stratum (not pooled in v3.0 Step 1)"),
 "HOWOLD-BP": dict(rx=r"HOWOLD", primary_pmid="", af_pmid="", status="Ongoing/protocol only"),
 "NCT04347330 (AF patients)": dict(rx=r"NCT04347330|Intensive Blood Pressure Control on Cardiovascular Risk Reduction in Patients with Atri", primary_pmid="", af_pmid="", status="Population already has AF (protocol/SAP only); not eligible for incident AF"),
}
def tag(text):
    for k, t in TRIALS.items():
        if re.search(t["rx"], text, re.I): return k
    return ""
rows = []
for r in d["pubmed_records"]:
    txt = " ".join([r["title"], r["abstract"], r["nct"]]); trial = tag(txt)
    if trial:
        t = TRIALS[trial]
        dec = "include_primary_report" if r["pmid"] in (t["primary_pmid"], t["af_pmid"]) and t["status"].startswith("INCLUDED") else ("flag_secondary_new_record" if trial == "SMAC-AF" and r["pmid"] == "28228428" else "linked_report_of_identified_trial")
        reason = t["status"] if dec != "linked_report_of_identified_trial" else f"secondary/companion report of {trial}"
    elif ACUTE.search(r["title"]): dec, reason = "exclude", "acute/perioperative/critical-care or non-adult setting (not chronic BP-target strategy)"
    elif NONPRIMARY_PT.search(r["pubtypes"]) or NONPRIMARY_TI.search(r["title"]): dec, reason = "exclude", "not a primary trial report (review/meta-analysis/editorial/comment/protocol)"
    else: dec, reason = "exclude_rule_flag_for_human_check", "no randomised intensive-vs-standard BP-TARGET comparison identified in title/abstract (drug-vs-drug, implementation, monitoring or other strategy)"
    rows.append(dict(source="PubMed", record_id=r["pmid"], year=r["year"], nct=r["nct"], in_queryA=r["in_A"], in_queryB_AF=r["in_B"], trial=trial, decision=dec, reason=reason, title=r["title"][:300]))
pmids = {r["pmid"] for r in d["pubmed_records"]}
for r in d["europepmc_records"]:
    if r["pmid"] in pmids: continue
    trial = tag(r["title"] or ""); dec = "linked_report_of_identified_trial" if trial else ("exclude" if ACUTE.search(r["title"] or "") or NONPRIMARY_TI.search(r["title"] or "") else "exclude_rule_flag_for_human_check")
    rows.append(dict(source="EuropePMC", record_id=r["pmcid"] or r["id"], year=r["year"], nct="", in_queryA="", in_queryB_AF="", trial=trial, decision=dec, reason=(f"companion report of {trial}" if trial else "not a primary BP-target RCT report / acute setting / review"), title=(r["title"] or "")[:300]))
for r in d["ctgov_records"]:
    trial = tag(" ".join([r["nct"], r["title"] or "", r["acronym"] or ""]))
    dec = "registry_record_of_identified_trial" if trial else ("exclude" if ACUTE.search((r["title"] or "") + " " + r["conditions"]) else "exclude_rule_flag_for_human_check")
    rows.append(dict(source="ClinicalTrials.gov", record_id=r["nct"], year="", nct=r["nct"], in_queryA="", in_queryB_AF="", trial=trial, decision=dec, reason=(TRIALS[trial]["status"] if trial else "not a chronic intensive-vs-standard BP-target RCT with AF results"), title=(r["title"] or "")[:300]))
with open(os.path.join(H, "intensive_bp_rct_search.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
from collections import Counter
summ = dict(run_timestamp_utc13=d["run_timestamp_utc13"], pubmed_queries=d["pubmed_queries"], pubmed_counts=d["pubmed_counts"], pubmed_unique=d["pubmed_unique"],
            europepmc_query=d["europepmc_query"], europepmc_count=d["europepmc_count"], ctgov_query=d["ctgov_query"], ctgov_count=d["ctgov_count"],
            decisions_by_source={s: dict(Counter(r["decision"] for r in rows if r["source"] == s)) for s in ("PubMed", "EuropePMC", "ClinicalTrials.gov")},
            target_trials={k: dict(status=v["status"], primary_pmid=v["primary_pmid"], af_pmid=v["af_pmid"], n_records=sum(1 for r in rows if r["trial"] == k)) for k, v in TRIALS.items()},
            known_trial_capture={k: (TRIALS[k]["primary_pmid"] in pmids) for k in ("SPRINT", "ACCORD-BP", "STEP", "Cardio-Sis", "ESPRIT", "BPROAD")},
            conclusion="All four pooled trials (SPRINT, ACCORD-BP, STEP, Cardio-Sis) and ESPRIT/BPROAD are captured by the systematic search; no additional chronic BP-target RCT reporting incident AF was identified in title/abstract. One new secondary record (SMAC-AF, recurrent AF after ablation) identified.",
            caveat="Single-reviewer rule-based title/abstract screening with manual adjudication of trial identities; records labelled exclude_rule_flag_for_human_check need duplicate human verification. Full texts of non-AF-reporting BP-target trials (other than ESPRIT/BPROAD abstract+registry) were not checked.")
json.dump(summ, open(os.path.join(H, "intensive_bp_rct_search.json"), "w"), indent=1)
print(json.dumps(summ["decisions_by_source"]), json.dumps(summ["known_trial_capture"]))
for k, v in summ["target_trials"].items(): print(k, v["n_records"])
