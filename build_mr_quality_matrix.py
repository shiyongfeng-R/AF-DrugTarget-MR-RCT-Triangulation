#!/usr/bin/env python3
"""MR quality-assessment matrix (v3.0). Values are VERBATIM regex snippets from the locally stored full texts
(stage21_v31/audit_work/fulltext_txt/<study>.txt); 'NR' = not found in the stored text (not necessarily absent from supplements).
Needs human verification before use in the manuscript."""
import re, os, pandas as pd, json
H = os.path.dirname(os.path.abspath(__file__)); TXT = os.path.join(H, "..", "audit_work", "fulltext_txt")
MR = pd.read_csv(os.path.join(H, "mr_study_level_inputs.csv")); OV = pd.read_csv(os.path.join(H, "af_gwas_cohort_overlap_matrix.csv"))
AB = json.load(open(os.path.join(H, "abstract_only_status.json")))
PAT = dict(F_stat=r"F[- ]?statistics?[^.;]{0,90}?\b\d+(?:\.\d+)?", R2=r"(?:\bR2\b|R\^?2 |variance explained|proportion of variance)[^.;]{0,90}",
           cis_window=r"(?:±|\+/-|within)\s?\d{2,4}\s?(?:kb|kilobases?|Kb)[^.;]{0,60}", LD_r2_threshold=r"r\s?2\s?(?:<|＜|less than)\s?0?\.\d+[^.;]{0,40}",
           pleiotropy_checks=r"(?:MR-Egger|MR Egger|Egger intercept|MR-PRESSO|weighted median|Cochran'?s Q|Steiger)", PP_H4=r"PP\.?\s?H4[^.;]{0,15}?[=:]?\s?0?\.\d+[^.;]{0,60}",
           PP_H3=r"PP\.?\s?H3[^.;]{0,15}?[=:]?\s?0?\.\d+[^.;]{0,60}", sample_overlap=r"(?:sample overlap|overlapping samples|overlap between)[^.]{0,140}")
rows = []
for _, r in MR.iterrows():
    sid = re.sub(r"-(EAS|FG|NL|XO|HbA1c|BMI)$", "", r.study_id); p = os.path.join(TXT, sid + ".txt")
    t = open(p).read() if os.path.exists(p) else ""
    d = dict(study_id=r.study_id, mr_class=r.mr_class, gene=r.gene, text_available=bool(len(t) > 5000), fulltext_status=AB.get(sid, {}).get("note", "full text on file"))
    for k, pat in PAT.items():
        if k == "pleiotropy_checks":
            hits = sorted({m.group(0) for m in re.finditer(pat, t, re.I)}); d[k] = "; ".join(hits) if hits else "NR"
        else:
            m = re.search(pat, t, re.I); d[k] = m.group(0).strip()[:200] if m else "NR"
    d["coloc_v29_record"] = r.coloc; d["population_ancestry"] = r.ancestry
    o = OV[(OV.study_id == r.study_id) & (OV.mr_class == r.mr_class)].iloc[0]
    d["AF_outcome_cohorts"] = o.af_cohort_set; d["AF_cases"] = o.af_cases; d["exposure_unit"] = r.unit
    d["direction_drug_like"] = "benefit (OR<1)" if r.estimate < 1 else "harm (OR>1)"
    rows.append(d)
Q = pd.DataFrame(rows)
# curated, source-checked colocalisation details (verbatim, 13 Dec 2026)
CUR = {("MR-105", "PCSK9"): "PP.H4=0.95 for LDL-C GWAS (GLGC) vs AF at the PCSK9 locus, EUR (Rosoff 2024 Figure; trait colocalised = circulating LDL-C, NOT PCSK9 expression or protein); PP.H3 NR in stored text",
       ("MR-075", "GLP1R"): "PP.H4=0.007 for GLP1R eQTL (eQTLGen, lead SNP rs9283907) vs AF (FinnGen r10); PP.H3 NOT reported in text (Fig. 2 image not inspected) -> NR",
       ("MR-105", "HMGCR"): "No AF colocalisation reported; CAD PP.H4=0.553 only"}
Q["coloc_curated"] = [CUR.get((a, b), "") for a, b in zip(Q.study_id, Q.mr_class)]
Q.to_csv(os.path.join(H, "mr_quality_assessment_matrix.csv"), index=False)
print(len(Q), "rows;", "non-NR counts:", {k: int((Q[k] != "NR").sum()) for k in PAT})
