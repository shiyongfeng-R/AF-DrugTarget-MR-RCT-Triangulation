#!/usr/bin/env python3
"""v3.0 Step 1 re-analysis (EHJ AF drug-target MR vs RCT). Requires numpy, scipy, pandas.
New in v3.0 (13 Dec 2026, Samoa UTC+13):
  1. AF-GWAS COHORT-SET INTERSECTION GUARD: every MR row is mapped to the set of underlying AF cohorts
     (Nielsen 2018 = HUNT+deCODE+MGI+DiscovEHR+UKB+AFGen; Roselli 2018 EUR = AFGen+UKB; Christophersen 2017 discovery = AFGen only, UKB was replication only; etc.).
     In the STRICT primary MR pool no two studies may share ANY cohort and no study may have NR cohort composition.
  2. Pre-specified selection rule per target: (i) if >=2 strictly cohort-disjoint estimates exist, pool the largest disjoint set
     (ties: full-text verified > larger AF case count); (ii) otherwise one representative study = full-text verified > largest AF case
     count > most recent; the multi-study pool is reported as SENSITIVITY (potential sample overlap).
  3. Full-text-verified MR only sensitivity.
  4. MRA: FINE-HEART (HR) and HFrEF MRA (RR) reported SEPARATELY; no HR+RR pooled primary.
  5. Intensive BP: unscaled primary + LOO; study-ECG-ascertained trials only (SPRINT + ACCORD-BP); per-10 mmHg exploratory.
  6. Robustness matrix across (a) REML, (b) modified HK, (c) strict cohort-independent MR, (d) adjudicated/study-ECG RCTs, (e) full-text MR.
"""
import math, os, sys, json, itertools, re
import numpy as np, pandas as pd
from scipy import optimize, stats
HERE = os.path.dirname(os.path.abspath(__file__)); Z = stats.norm.ppf(0.975)
# Options (defaults = v3.3 primary analysis):
#   --unit-rule=keep|exclude        keep (default): Li 2024 (MR-104) stays eligible for the strict pool (unit verified against source data);
#                                   exclude: MR-104 is dropped from the strict pool (v3.2 draft rule of 14 Dec 2026)
#   --li2024-se=recomputed|published recomputed (default): MR-104 log-OR and SE from the SNP-level IVW recomputation (li2024_snp_level_recomputation.csv)
#                                   are primary and the published-CI-derived SEs are the sensitivity analysis; published: the reverse (v3.0-v3.1 inputs as primary).
#                                   Both settings are pinned (expected_*_v33.csv and expected_*_v33_li2024_published.csv) and write the standard output files.
# --unit-rule=exclude skips the pinned-value checks and writes its outputs with a suffix, so the standard output files are never overwritten.
ARGS = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
UNIT_RULE = ARGS.get("unit-rule", "keep"); LI2024_SE = ARGS.get("li2024-se", "recomputed")
assert UNIT_RULE in ("keep", "exclude") and LI2024_SE in ("recomputed", "published"), ARGS
DEFAULT = UNIT_RULE == "keep"   # pinned settings
PSFX = "" if LI2024_SE == "recomputed" else "_li2024_published"   # suffix of the pinned expected-value files for this setting
def OUT(name):
    if DEFAULT: return os.path.join(HERE, name)
    b, e = os.path.splitext(name); return os.path.join(HERE, f"{b}__{UNIT_RULE}_{LI2024_SE}{e}")
def PIN(cond, msg=None):
    if DEFAULT: assert cond, msg
def tau2_reml(y, v):
    if len(y) < 2: return 0.0
    def nll(t2):
        w = 1 / (v + t2); mu = np.sum(w * y) / np.sum(w)
        return 0.5 * (np.sum(np.log(v + t2)) + np.log(np.sum(w)) + np.sum(w * (y - mu) ** 2))
    r = optimize.minimize_scalar(nll, bounds=(0, max(10.0, 10 * np.var(y) + 1)), method="bounded")
    return 0.0 if nll(0) <= nll(r.x) else float(r.x)
def meta(y, se):
    y = np.asarray(y, float); v = np.asarray(se, float) ** 2; k = len(y)
    wf = 1 / v; muf = np.sum(wf * y) / np.sum(wf); Q = float(np.sum(wf * (y - muf) ** 2))
    I2 = max(0.0, (Q - (k - 1)) / Q) * 100 if (k > 1 and Q > 0) else 0.0
    t2 = tau2_reml(y, v); w = 1 / (v + t2); mu = float(np.sum(w * y) / np.sum(w)); s = math.sqrt(1 / np.sum(w))
    o = dict(k=k, est=math.exp(mu), lo=math.exp(mu - Z * s), hi=math.exp(mu + Z * s), I2=I2, HK_lo=np.nan, HK_hi=np.nan)
    if k > 1:
        q = float(np.sum(w * (y - mu) ** 2) / (k - 1)); tc = stats.t.ppf(0.975, k - 1); sh = s * math.sqrt(max(q, 1.0))
        o.update(HK_lo=math.exp(mu - tc * sh), HK_hi=math.exp(mu + tc * sh))
    RAW[id(o)] = (y, np.sqrt(v)); return o
RAW = {}
# Pooling guard. Trials: a pooled set must share one effect type (HR, RR, OR), one AF data type (af_data_type, the ascertainment/source class),
# one time window and one analysis role. MR: one exposure unit and one measure. Endpoint definitions are not classified by the code;
# they were checked manually (trial_level_inputs.csv, endpoint_definition). Mixed inputs raise instead of being pooled.
class MixedInputs(Exception): pass
def _unit_key(u): return re.sub(r"\s*\(.*$", "", str(u)).strip().lower()
def guard(d):
    if "effect_type" in d.columns:
        for col in ("effect_type", "af_data_type", "time_window", "role"):
            if d[col].astype(str).nunique() > 1: raise MixedInputs(f"{col}: " + " | ".join(sorted(d[col].astype(str).unique())))
    if "unit" in d.columns:
        if d.unit.map(_unit_key).nunique() > 1: raise MixedInputs("unit: " + " | ".join(sorted(d.unit.map(_unit_key).unique())))
        if d.measure.astype(str).nunique() > 1: raise MixedInputs("measure: " + " | ".join(sorted(d.measure.astype(str).unique())))
def pool(d):
    if len(d) == 0: return None
    guard(d)
    if len(d) == 1:
        r = d.iloc[0]; return dict(k=1, est=float(r.estimate), lo=float(r.ci_lo), hi=float(r.ci_hi), I2=0.0, HK_lo=np.nan, HK_hi=np.nan)
    return meta(d.log_estimate.values, d.se_log.values)
def safe_pool(d, label=""):
    try: return pool(d)
    except MixedInputs as e:
        print(f"  not pooled ({label}): mixed inputs -> {e}"); NOT_POOLED[label] = str(e); return None
NOT_POOLED = {}
def _guard_selftest():
    base = dict(effect_type="RR", af_data_type="publication AF outcome", time_window="t", role="r", log_estimate=0.0, se_log=0.1, estimate=1.0, ci_lo=0.8, ci_hi=1.2)
    for col, other in (("effect_type", "HR"), ("af_data_type", "SAE table"), ("time_window", "u"), ("role", "s")):
        d = pd.DataFrame([base, dict(base, **{col: other})])
        try: guard(d); raise AssertionError("guard accepted mixed " + col)
        except MixedInputs: pass
    guard(pd.DataFrame([base, base]))
    mb = dict(unit="per 1 SD", measure="OR", log_estimate=0.0, se_log=0.1, estimate=1.0, ci_lo=0.8, ci_hi=1.2)
    for col, other in (("unit", "per 10 mmHg"), ("measure", "HR")):
        d = pd.DataFrame([mb, dict(mb, **{col: other})])
        try: guard(d); raise AssertionError("guard accepted mixed " + col)
        except MixedInputs: pass
    guard(pd.DataFrame([mb, dict(mb, unit="per 1 SD (verified)")]))   # annotation in brackets does not change the unit key
_guard_selftest()
def fmt(m):
    if m is None: return "no estimate"
    s = f"{m['est']:.2f} ({m['lo']:.2f}-{m['hi']:.2f}) k={m['k']} I2={m['I2']:.0f}%"
    return s + (f" HK {m['HK_lo']:.2f}-{m['HK_hi']:.2f}" if m['k'] > 1 else "")
T = pd.read_csv(os.path.join(HERE, "trial_level_inputs.csv")); MR = pd.read_csv(os.path.join(HERE, "mr_study_level_inputs.csv"))
MR["pooled_primary"] = MR.pooled_primary.astype(str).str.lower().eq("true")
MR_PUB = MR.copy()   # published-CI version of every row (used for the published-SE sensitivity of MR-104)
# v3.2 (15 Dec 2026, decided by Prof. Shi): Li 2024 (MR-104) LDL-C exposure verified as per 1-SD against the GLGC 2013 source summary statistics
# (Willer 2013, jointGwasMc_LDL): all 21 PCSK9/HMGCR instruments in its Table 2 match by rsID, allele, beta and SE. Its published 95% CIs are symmetric on
# the OR scale (approximate), so the IVW log-OR and SE are recomputed from the instrument-level data (GLGC 2013 exposure x Nielsen 2018 AF, GCST006414).
# IVW with multiplicative random effects (SE scaled by sqrt(Q/df) only when Q/df > 1; here Q/df < 1 for both targets, so SE = fixed-effect SE).
# Evidence that the published intervals are OR +/- 1.96 x SE(OR): Li 2024 Supplementary Table S1 prints an MR-Egger OR of 0.42 (-0.36-1.20) (HMGCR, CHD),
# a negative lower bound impossible on the ratio scale. The recomputed PCSK9 SE reproduces the published IVW P value (0.0144 vs 0.014445).
LI = pd.read_csv(os.path.join(HERE, "li2024_snp_level_recomputation.csv"))
assert len(LI) == 21 and (LI.glgc_match == "exact").all()
LI2024 = {}
for tgt, d in LI.groupby("target"):
    bx, by, sy = d.beta_ldl_sd_li2024.values, d.beta_af_aligned.values, d.se_af.values
    b = float(np.sum(bx * by / sy ** 2) / np.sum(bx ** 2 / sy ** 2)); se_f = math.sqrt(1 / np.sum(bx ** 2 / sy ** 2))
    Q = float(np.sum(((by - b * bx) / sy) ** 2)); se = se_f * math.sqrt(max(1.0, Q / (len(d) - 1)))
    LI2024[tgt] = dict(n_snps=len(d), log_or_per_sd_lower=-b, se=se, Q=Q, df=len(d) - 1, OR=math.exp(-b), lo=math.exp(-b - Z * se), hi=math.exp(-b + Z * se))
assert LI2024["PCSK9"]["n_snps"] == 13 and LI2024["HMGCR"]["n_snps"] == 8
print("Li 2024 (MR-104) SNP-level IVW recomputation (per 1-SD lower LDL-C): " + "; ".join(f"{t} {v['OR']:.4f} ({v['lo']:.4f}-{v['hi']:.4f}) log-OR {v['log_or_per_sd_lower']:.6f} SE {v['se']:.6f} Q={v['Q']:.2f} df={v['df']}" for t, v in LI2024.items()))
MR_REC = MR.copy()
for tgt, v in LI2024.items():
    ix = (MR_REC.study_id == "MR-104") & (MR_REC.mr_class == tgt); assert ix.sum() == 1, tgt
    MR_REC.loc[ix, ["log_estimate", "se_log", "estimate", "ci_lo", "ci_hi"]] = [v["log_or_per_sd_lower"], v["se"], v["OR"], v["lo"], v["hi"]]
for tgt, v in LI2024.items():
    _pz = 2 * stats.norm.sf(abs(v["log_or_per_sd_lower"]) / v["se"]); v["p"] = _pz
    _pub = MR_PUB[(MR_PUB.study_id == "MR-104") & (MR_PUB.mr_class == tgt)].iloc[0]
    print(f"  {tgt}: published OR {_pub.estimate:.2f} ({_pub.ci_lo:.2f}-{_pub.ci_hi:.2f}), back-derived log-OR {_pub.log_estimate:.4f} SE {_pub.se_log:.4f} | recomputed log-OR {v['log_or_per_sd_lower']:.4f} SE {v['se']:.4f}, P = {_pz:.4f}")
assert abs(LI2024["PCSK9"]["p"] - 0.014445) < 5e-4   # published IVW P value (Li 2024 Supplementary Table S1)
_LIC = []
for tgt, v in LI2024.items():
    _pub = MR_PUB[(MR_PUB.study_id == "MR-104") & (MR_PUB.mr_class == tgt)].iloc[0]
    _LIC.append(dict(target=tgt, n_snps=v["n_snps"], published_OR=_pub.estimate, published_ci_lo=_pub.ci_lo, published_ci_hi=_pub.ci_hi,
                     published_derived_log_or=round(_pub.log_estimate, 4), published_derived_se=round(_pub.se_log, 4),
                     recomputed_OR=round(v["OR"], 3), recomputed_ci_lo=round(v["lo"], 3), recomputed_ci_hi=round(v["hi"], 3),
                     recomputed_log_or=round(v["log_or_per_sd_lower"], 4), recomputed_se=round(v["se"], 4), recomputed_P=round(v["p"], 4),
                     cochran_Q=round(v["Q"], 2), df=v["df"], primary_in_this_run=LI2024_SE))
pd.DataFrame(_LIC).to_csv(OUT("li2024_published_vs_recomputed_v33.csv"), index=False)
if LI2024_SE == "recomputed":
    for tgt, v in LI2024.items():
        ix = (MR.study_id == "MR-104") & (MR.mr_class == tgt); assert ix.sum() == 1, tgt
        MR.loc[ix, ["log_estimate", "se_log", "estimate", "ci_lo", "ci_hi"]] = [v["log_or_per_sd_lower"], v["se"], v["OR"], v["lo"], v["hi"]]
# v3.0 Step 2 (approved by Prof. Shi): distinct genes are NEVER conflated -> PPARG and RAS split per gene
GENE_SPLIT = {("PPARG", "PPARG"): "PPARG-gene", ("PPARG", "RXRB"): "RXRB-gene", ("RAS-inhibition", "ACE"): "ACE-gene", ("RAS-inhibition", "AGTR1"): "AGTR1-gene"}
MR["mr_class"] = [GENE_SPLIT.get((c, g), c) for c, g in zip(MR.mr_class, MR.gene)]
NO_SINGLE_REP = {"SGLT2"}
# v3.3 (audit item 6): the SD of HbA1c is not verifiably the same across the SGLT2 studies (Li 2024 and Huang 2025 both define 1 SD as "6.75 mmol/mol or 1.09%",
# two values that are not equivalent (1.09 percentage points = 11.9 mmol/mol); Li 2023 does not state the SD). The three estimates are reported separately;
# pooled values are sensitivity analyses only.
SINGLE_ONLY = {"TSH-lower": "estimates differ in effect type (HR, OR) and share AF GWAS cohorts (MR-154, MR-138, MR-155: AFGen/UKB); each study is reported singly, Larsson 2019 (MR-154) is the primary estimate"}   # v3.4: no pooled TSH value of any kind
UNIT_UNRESOLVED = {"SGLT2": "HbA1c SD definitions not verifiably equivalent (Li 2024/Huang 2025: '6.75 mmol/mol or 1.09%'; Li 2023: not stated); three estimates reported separately"}   # if only one SGLT2 study were selectable, report the range rather than one extreme study (v3.2: a disjoint pair exists, so not triggered)
# v3.2: estimates whose exposure unit is inferred rather than stated by the authors are excluded from the STRICT primary pool and kept in the candidate (sensitivity) pool
# Li 2024 (MR-104) does not state its LDL-C scale, but the scale was verified against the source GWAS on 15 Dec 2026 (see above) -> no study is excluded
# under the default rule; --unit-rule=exclude reproduces the 14 Dec 2026 draft in which MR-104 left the strict pool.
UNIT_INFERRED = set() if UNIT_RULE == "keep" else {"MR-104"}
# ---------------- 1. AF GWAS cohort-set mapping ----------------
EXPAND = {"Nielsen2018": {"HUNT", "deCODE", "MGI", "DiscovEHR", "UKB", "AFGen"}, "Roselli2018": {"AFGen", "UKB"}, "AFGen": {"AFGen"},
          "UKB": {"UKB"}, "FinnGen": {"FinnGen"}, "HUNT": {"HUNT"}, "BBJ": {"BBJ"}, "CGPS": {"CCHS_CGPS"}, "NR": {"NR"}}
def cohorts(label):
    s = set()
    for tok in str(label).split("+"):
        s |= EXPAND.get(tok.strip(), {"NR"})
    return frozenset(s)
CASES0 = json.load(open(os.path.join(HERE, "af_gwas_case_counts.json")))
MR["af_cohorts"] = [cohorts(CASES0.get(s, {}).get("override") or (CASES0.get(s, {}).get("override_union") and None) or a) | (cohorts(a) if CASES0.get(s, {}).get("override") else frozenset()) for s, a in zip(MR.study_id, MR.af_gwas)]
# v3.3 (audit item 8): a row whose AF-GWAS label combines a known cohort with an unresolved (NR) component keeps the NR flag and is never eligible for the strict pool
FT = json.load(open(os.path.join(HERE, "abstract_only_status.json")))
ABSTRACT_ONLY = {k for k, v in FT.items() if v["status_v30"] == "abstract_only"}
MR["fulltext_verified"] = ~MR.study_id.str.replace(r"-(EAS|FG|NL|XO|HbA1c|BMI)$", "", regex=True).isin(ABSTRACT_ONLY)
CASES = json.load(open(os.path.join(HERE, "af_gwas_case_counts.json")))
MR["af_cases"] = MR.study_id.map(lambda s: CASES.get(s, {}).get("cases"))
rows = []
for _, r in MR.iterrows():
    same = MR[(MR.mr_class == r.mr_class) & (MR.index != _)]
    ov = [f"{x.study_id}:{'+'.join(sorted(r.af_cohorts & x.af_cohorts))}" for _, x in same.iterrows() if (r.af_cohorts & x.af_cohorts) or "NR" in r.af_cohorts or "NR" in x.af_cohorts]
    rows.append(dict(study_id=r.study_id, mr_class=r.mr_class, gene=r.gene, ancestry=r.ancestry, af_gwas_label=r.af_gwas, af_gwas_dataset_v29=r.af_gwas_dataset,
                     af_cohort_set="|".join(sorted(r.af_cohorts)), af_cases=r.af_cases if r.af_cases else "NR", af_cases_source=CASES.get(r.study_id, {}).get("source", "NR"),
                     exposure_gwas=CASES.get(r.study_id, {}).get("exposure_gwas", "NR"), fulltext_verified=bool(r.fulltext_verified), v29_pooled_primary=bool(r.pooled_primary),
                     overlapping_studies_same_class="; ".join(ov) if ov else "none"))
OVM = pd.DataFrame(rows)
# ---------------- 2. strict cohort-independent selection ----------------
CAND = MR[MR.pooled_primary].copy()      # v2.9 unit-harmonised EUR candidates (one row per study x target)
def disjoint(sub): return all(not (a & b) for a, b in itertools.combinations(sub.af_cohorts, 2)) and not any("NR" in c for c in sub.af_cohorts)
strict_rows, decisions = [], {}
for c, g in CAND.groupby("mr_class", sort=False):
    g = g[~g.af_cohorts.map(lambda s: "NR" in s) & ~g.study_id.isin(UNIT_INFERRED) & g.fulltext_verified]   # v3.3: source-confirmed AND cohort-resolved AND unit-checked
    if c in UNIT_UNRESOLVED:
        decisions[c] = dict(mode="not pooled: " + UNIT_UNRESOLVED[c], selected=[], candidates=list(g.study_id), overlapping_dropped=[], range=f"{g.estimate.min():.2f}-{g.estimate.max():.2f}")
        continue
    best = None
    for k in range(len(g), 0, -1):
        sets = [g.loc[list(ix)] for ix in itertools.combinations(g.index, k) if disjoint(g.loc[list(ix)]) and g.loc[list(ix)].measure.nunique() == 1]
        if sets:
            best = max(sets, key=lambda s: (s.fulltext_verified.sum(), np.nansum(pd.to_numeric(s.af_cases, errors="coerce").fillna(0)), s.study_id.max())); break
    if best is None: continue
    if c in NO_SINGLE_REP and len(best) == 1 and len(g) > 1:
        decisions[c] = dict(mode="no single representative: heterogeneous estimates across UKB-overlapping studies (range reported)", selected=[], candidates=list(g.study_id),
                            overlapping_dropped=[], range=f"{g.estimate.min():.2f}-{g.estimate.max():.2f}")
        continue
    mode = "pooled strictly cohort-disjoint estimates" if len(best) > 1 else ("single study (only candidate)" if len(g) == 1 else "single representative (all candidates share cohorts)")
    decisions[c] = dict(mode=mode, selected=list(best.study_id), candidates=list(g.study_id), overlapping_dropped=sorted(set(g.study_id) - set(best.study_id)))
    strict_rows.append(best.assign(strict_primary=True))
STRICT = pd.concat(strict_rows)
for c, g in STRICT.groupby("mr_class"):
    assert disjoint(g), f"cohort overlap inside strict primary pool {c}"
    assert not any("NR" in s for s in g.af_cohorts)
OVM["v30_strict_primary"] = OVM.apply(lambda r: any((STRICT.study_id == r.study_id) & (STRICT.mr_class == r.mr_class)), axis=1)
OVM.to_csv(OUT("af_gwas_cohort_overlap_matrix.csv"), index=False)
res = {}
print("=" * 90); print("D. MR: v2.9 candidate pool (REML) vs v3.0 STRICT cohort-independent primary"); print("=" * 90)
for c, g in CAND.groupby("mr_class", sort=False):
    # v3.4 (audit item 1): no pooled MR value is reported where the exposure unit is unresolved (SGLT2) or the effect types differ (HR with OR: TSH); such studies are listed singly
    gp = g
    if c in UNIT_UNRESOLVED: gp = g.iloc[0:0]; NOT_POOLED[f"MR_v29pool:{c}"] = "exposure unit: " + UNIT_UNRESOLVED[c]
    elif c in SINGLE_ONLY: gp = g.iloc[0:0]; NOT_POOLED[f"MR_v29pool:{c}"] = SINGLE_ONLY[c]
    elif g.measure.nunique() > 1:
        _m = g.measure.value_counts().index[0]; NOT_POOLED[f"MR_v29pool:{c}"] = "measure: " + ", ".join(g[g.measure != _m].study_id) + " (" + "/".join(g[g.measure != _m].measure.unique()) + ") listed separately"; gp = g[g.measure == _m]
    res[f"MR_v29pool:{c}"] = safe_pool(gp, f"MR_v29pool:{c}") if len(gp) else None; s = STRICT[STRICT.mr_class == c]; res[f"MR_strict:{c}"] = pool(s) if len(s) else None
    ft = g[g.fulltext_verified & ~g.af_cohorts.map(lambda x: "NR" in x)]
    if ft.measure.nunique() > 1:
        _m = ft.measure.value_counts().index[0]; NOT_POOLED[f"MR_fulltext:{c}"] = "measure: " + ", ".join(ft[ft.measure != _m].study_id) + " (" + "/".join(ft[ft.measure != _m].measure.unique()) + ") listed separately"; ft = ft[ft.measure == _m]
    res[f"MR_fulltext:{c}"] = safe_pool(ft, f"MR_fulltext:{c}") if (len(ft) and c not in UNIT_UNRESOLVED and c not in SINGLE_ONLY) else None   # full-text-only; cohort overlap allowed (sensitivity)
    if c in SINGLE_ONLY: NOT_POOLED[f"MR_fulltext:{c}"] = SINGLE_ONLY[c]
    d = decisions.get(c, {})
    print(f"{c:16s} v2.9-candidates {fmt(res[f'MR_v29pool:{c}'])}\n{'':16s} STRICT [{d.get('mode')}: {', '.join(d.get('selected', []))}] {fmt(res[f'MR_strict:{c}'])}"
          f"\n{'':16s} full-text-only {fmt(res[f'MR_fulltext:{c}'])}")
assert decisions["SBP-genome-wide"]["mode"].startswith("single representative")
# v3.2: AF outcome sources corrected from the primary papers: MR-077 Huang 2025 = FinnGen R11 (UKB only for HbA1c exposure); MR-109 Li 2023 = AFGen 2017
# discovery (Christophersen 2017; UKB used only for replication); MR-099 Li 2024 = Nielsen 2018 (includes UKB and AFGen; no FinnGen).
# Largest disjoint sets have k = 2 ({MR-099, MR-077} and {MR-109, MR-077}); the pre-specified tie-break (larger AF case count) selects MR-099 + MR-077.
assert decisions["SGLT2"]["mode"].startswith("not pooled") and res["MR_strict:SGLT2"] is None, decisions["SGLT2"]
for _sid in ("MR-099", "MR-109", "MR-077"):
    res[f"MR_single:SGLT2:{_sid}"] = pool(MR[(MR.mr_class == "SGLT2") & (MR.study_id == _sid)])
print("  SGLT2: three HbA1c-scaled studies reported singly (range 0.47-1.11); no pooled value is computed (unit unresolved)")
_sbp = res["MR_strict:SBP-genome-wide"]; assert decisions["SBP-genome-wide"]["selected"] == ["MR-143"] and [round(_sbp[x], 2) for x in ("est", "lo", "hi")] == [0.85, 0.82, 0.90], _sbp
# v3.1: Chen 2024 (MR-S00134) instrument is urinary sodium (GCST90013989), not HbA1c -> never in the SGLT2 HbA1c pool
assert "MR-S00134" not in decisions["SGLT2"]["candidates"] and len(decisions["SGLT2"]["candidates"]) == 3
assert res["MR_v29pool:SGLT2"] is None and res["MR_fulltext:SGLT2"] is None
_c = MR[MR.study_id == "MR-S00134"].iloc[0]; print(f"  Chen 2024 (MR-S00134; urinary-sodium SLC5A2 instrument; listed separately, not pooled): {_c.estimate:.2f} ({_c.ci_lo:.2f}-{_c.ci_hi:.2f})")
for gcls in ("PPARG-gene", "RXRB-gene", "ACE-gene", "AGTR1-gene"):
    assert decisions[gcls]["mode"] == "single study (only candidate)", gcls
assert "PPARG" not in decisions and "RAS-inhibition" not in decisions, "distinct genes conflated"
# TSH: CGPS (MR-182, Dalila 2023, individual-level Copenhagen data) vs AFGen 2018/UKB (MR-154): no shared cohort in our mapping;
# Roselli 2018 supplementary cohort list was not accessible on the box -> strict estimate carries an explicit 'presumed disjoint' caveat
# v3.3 (audit item 7): MR-182 (Dalila 2023) is abstract-only; its effect type and cohort composition cannot be confirmed -> strict TSH = Larsson 2019 (MR-154) alone;
# v3.4: no TSH pool of any kind is computed (candidate, full-text and overlap-tolerant pools removed); the MR-154 + MR-182 pool (v3.2 'strict', 1.17) is no longer computed, because MR-182 is a hazard ratio and MR-154 an odds ratio.
assert decisions["TSH-lower"]["selected"] == ["MR-154"], decisions["TSH-lower"]
assert "MR_sens_v33pair:TSH-lower:MR154_MR182" not in res
assert res["MR_v29pool:TSH-lower"] is None and res["MR_fulltext:TSH-lower"] is None and "MR_overlap_sens:TSH-lower" not in res
print("TSH strict (Larsson 2019 alone):", fmt(res["MR_strict:TSH-lower"]), "| full-text-verified only:", fmt(res["MR_fulltext:TSH-lower"]))
# v3.2 (default): PCSK9 and HMGCR strict = MR-105 (FinnGen) + MR-104 (Nielsen 2018; cohort-disjoint), MR-104 with the recomputed SE
if UNIT_RULE == "keep":
    assert set(decisions["PCSK9"]["selected"]) == {"MR-105", "MR-104"} and set(decisions["HMGCR"]["selected"]) == {"MR-105", "MR-104"}, (decisions["PCSK9"], decisions["HMGCR"])
else:
    assert decisions["PCSK9"]["selected"] == ["MR-105"] and decisions["HMGCR"]["selected"] == ["MR-105"]
_SP = {"recomputed": {"PCSK9": [0.80, 0.60, 1.07, 0.12, 5.31], "HMGCR": [1.11, 1.01, 1.23, 0.58, 2.11]},
       "published": {"PCSK9": [0.80, 0.59, 1.07, 0.12, 5.43], "HMGCR": [1.11, 1.01, 1.22, 0.61, 2.03]}}[LI2024_SE]
for _t in ("PCSK9", "HMGCR"):
    PIN([round(res[f"MR_strict:{_t}"][x], 2) for x in ("est", "lo", "hi", "HK_lo", "HK_hi")] == _SP[_t], res[f"MR_strict:{_t}"])
# both MR-104 SE versions are always reported (whichever is primary): recomputed SNP-level IVW SE vs SE back-derived from the published CI
for _t in ("PCSK9", "HMGCR"):
    res[f"MR_li2024_recomputed:{_t}"] = pool(MR_REC[(MR_REC.mr_class == _t) & MR_REC.study_id.isin(["MR-105", "MR-104"])])
    res[f"MR_li2024_publishedCI:{_t}"] = pool(MR_PUB[(MR_PUB.mr_class == _t) & MR_PUB.study_id.isin(["MR-105", "MR-104"])])
    print(f"  {_t} MR-105 + MR-104, recomputed MR-104 SE: {fmt(res[f'MR_li2024_recomputed:{_t}'])} | published-CI-derived SE: {fmt(res[f'MR_li2024_publishedCI:{_t}'])}")
    res[f"MR_MR105_alone:{_t}"] = pool(MR[(MR.mr_class == _t) & (MR.study_id == "MR-105")])
# sensitivity with all overlapping studies (incl. NR rows used in v2.9 sensitivities)
for c, add in (("PCSK9", ["MR-043"]), ("HMGCR", ["MR-043"])):
    d = MR[(MR.mr_class == c) & (MR.pooled_primary | MR.study_id.isin(add))]; d = d[d.measure == d.measure.value_counts().index[0]]; res[f"MR_overlap_sens:{c}"] = pool(d)   # v3.4: odds ratios only
    print(f"  overlap-tolerant sensitivity {c} + {add}: {fmt(res[f'MR_overlap_sens:{c}'])}")
# ---------------- 2b. PCSK9 LDL-C unit sensitivity (explicit vs inferred scale; added 13 Dec 2026 after primary-source audit) ----------------
# MR-104 (Li 2024) does not state the LDL-C scale; per-1-SD was VERIFIED against its exposure GWAS source data (GLGC 2013; 21/21 instruments matched, 15 Dec 2026).
# MR-043 (Hu 2026) states per SD (38.7 mg/dL) but its AF GWAS is NR (Supplementary Table 1 not on file) -> never in the strict primary pool.
UNIT_STATUS = {"MR-105": "explicit (per 1-SD lower LDL-C)", "MR-104": "verified against source GWAS (per 1-SD; GLGC 2013 summary statistics, 21/21 instruments matched; not stated in paper)", "MR-043": "explicit (per SD = 38.7 mg/dL); AF GWAS NR",
               "MR-101-FG": "explicit (per 1 mmol/L)", "MR-101-NL": "explicit (per 1 mmol/L)"}
P9 = MR[MR.mr_class == "PCSK9"].set_index("study_id", drop=False)
UNIT_SENS = [("primary_MR105_MR104", ["MR-105", "MR-104"], f"Strict primary (v3.2): MR-105 + MR-104 (MR-104 unit verified; {'recomputed' if LI2024_SE == 'recomputed' else 'published-CI-derived'} SE)"),
             ("MR105_alone", ["MR-105"], "MR-105 alone (FinnGen; unit stated by authors)"),
             ("MR104_alone", ["MR-104"], "MR-104 alone (" + ("recomputed SNP-level IVW" if LI2024_SE == "recomputed" else "published CI") + ")"),
             ("explicit_unit_MR105_MR043", ["MR-105", "MR-043"], "Explicit-unit studies only: MR-105 + MR-043 (MR-043 AF GWAS NR)"),
             ("per_mmol_MR101FG_MR101NL", ["MR-101-FG", "MR-101-NL"], "Per 1 mmol/L (Tao 2024): MR-101-FG + MR-101-NL (reciprocal-harmonised)")]
UROWS = []
print("\nPCSK9 LDL-C unit sensitivity (REML; modified HK)")
for key, ids, label in UNIT_SENS:
    m = pool(P9.loc[ids]); res["MR_unit_sens:PCSK9:" + key] = m
    print(f"  {label:78s} {fmt(m)}  [{m['est']:.3f} ({m['lo']:.3f}-{m['hi']:.3f})]")
    UROWS.append(dict(analysis=key, label=label, studies="+".join(ids), unit_status="; ".join(UNIT_STATUS[i] for i in ids), k=m["k"], estimate=round(m["est"], 3), ci_lo=round(m["lo"], 3), ci_hi=round(m["hi"], 3),
                      I2_pct=round(m["I2"], 0), HK_lo=None if m["k"] == 1 else round(m["HK_lo"], 2), HK_hi=None if m["k"] == 1 else round(m["HK_hi"], 2)))
pd.DataFrame(UROWS).to_csv(OUT("pcsk9_unit_sensitivity_v33.csv"), index=False)
def _r(k, e, lo, hi, hk=None):
    m = res["MR_unit_sens:PCSK9:" + k]; got = [round(m["est"], 2), round(m["lo"], 2), round(m["hi"], 2)] + ([round(m["HK_lo"], 2), round(m["HK_hi"], 2)] if hk else []); assert got == [e, lo, hi] + (list(hk) if hk else []), (k, got)
if DEFAULT: _r("MR105_alone", 0.68, 0.57, 0.81); _r("MR104_alone", *((0.92, 0.86, 0.98) if LI2024_SE == "recomputed" else (0.92, 0.85, 0.99))); _r("explicit_unit_MR105_MR043", 0.80, 0.60, 1.08, (0.12, 5.43)); _r("per_mmol_MR101FG_MR101NL", 0.85, 0.70, 1.03, (0.25, 2.93))
assert round(res["MR_unit_sens:PCSK9:explicit_unit_MR105_MR043"]["I2"]) == 90 and round(res["MR_unit_sens:PCSK9:per_mmol_MR101FG_MR101NL"]["I2"]) == 90
assert round(res["MR_unit_sens:PCSK9:explicit_unit_MR105_MR043"]["est"], 3) == 0.801 and round(res["MR_unit_sens:PCSK9:per_mmol_MR101FG_MR101NL"]["est"], 3) == 0.849
# ---------------- 3. RCT ----------------
prim = T[T.role == "primary"]
print("\n" + "=" * 90); print("A. RCT pools (REML; modified HK)"); print("=" * 90)
for a, d in prim.groupby("analysis", sort=False):
    if a == "MRA": continue
    res["RCT:" + a] = pool(d); print(f"{a:14s} {fmt(res['RCT:' + a])}")
# v3.3 (item 11): indication strata inherited from Raveendra et al. are re-pooled assuming no trial contributes to more than one stratum (not verifiable from the
# published summaries). Sensitivity analyses: leave-one-stratum-out (classes with >= 3 strata) and the single most informative stratum (smallest SE).
print("\nRaveendra strata: leave-one-stratum-out and most-informative-stratum sensitivity")
for a in ("SGLT2i", "GLP1RA", "Statin", "RAS"):
    d = prim[prim.analysis == a].reset_index(drop=True)
    if len(d) >= 3:
        for i in range(len(d)):
            lab = d.trial_or_stratum[i].split(" (")[0]; res[f"RCT_LOSO:{a}:without_{lab}"] = pool(d.drop(i)); print(f"  {a} without {lab:14s} {fmt(res[f'RCT_LOSO:{a}:without_{lab}'])}")
    j = int(d.se_log.values.argmin()); lab = d.trial_or_stratum[j].split(" (")[0]; res[f"RCT_MIS:{a}"] = pool(d.iloc[[j]]); print(f"  {a} most informative stratum ({lab}): {fmt(res[f'RCT_MIS:{a}'])}")
mra = prim[prim.analysis == "MRA"]; assert len(mra) == 2
fh = mra[mra.trial_or_stratum.str.startswith("FINE-HEART")]; hf = mra[mra.trial_or_stratum.str.startswith("HFrEF")]
res["RCT:MRA_FINE-HEART"] = pool(fh); res["RCT:MRA_HFrEF"] = pool(hf)
assert "RCT:MRA" not in res, "MRA must not be pooled across HR (FINE-HEART) and RR (HFrEF)"
print(f"MRA FINE-HEART (finerenone, adjudicated incident AF/AFL; HR): {fmt(res['RCT:MRA_FINE-HEART'])}  [primary clinical evidence]")
print(f"MRA HFrEF summary (Raveendra, AE-dominant; RR):            {fmt(res['RCT:MRA_HFrEF'])}  [population-specific supportive; NOT pooled]")
bp = prim[prim.analysis == "BP"].reset_index(drop=True)
for i in range(len(bp)): res[f"RCT:BP_no{bp.trial_or_stratum[i]}"] = pool(bp.drop(i)); print(f"  BP without {bp.trial_or_stratum[i]:11s} {fmt(res[f'RCT:BP_no{bp.trial_or_stratum[i]}'])}")
ecg = bp[bp.trial_or_stratum.isin(["SPRINT", "ACCORD-BP"])]; assert len(ecg) == 2
res["RCT:BP_ECG_only"] = pool(ecg); print(f"  BP study-ECG-ascertained only (SPRINT + ACCORD-BP): {fmt(res['RCT:BP_ECG_only'])}")
b10 = bp.copy(); f = 10.0 / b10.achieved_sbp_diff_mmhg; b10["log_estimate"] *= f; b10["se_log"] *= f
res["RCT:BP_per10"] = meta(b10.log_estimate, b10.se_log); print(f"  BP per 10 mmHg (exploratory; Cardio-Sis dSBP 3.8 mmHg -> x{10/3.8:.1f} extrapolation): {fmt(res['RCT:BP_per10'])}")
res["RCT:BP_per10_ECG_only"] = meta(b10[b10.trial_or_stratum.isin(['SPRINT','ACCORD-BP'])].log_estimate, b10[b10.trial_or_stratum.isin(['SPRINT','ACCORD-BP'])].se_log)
print(f"  BP per 10 mmHg, ECG-only: {fmt(res['RCT:BP_per10_ECG_only'])}")
pc = T[T.analysis == "PCSK9i_ODYSSEY_HR"]; assert len(pc) == 1 and pc.role.iloc[0] == "supportive_standalone" and pd.isna(pc.N_participants.iloc[0]); res["RCT:PCSK9i"] = pool(pc)   # published HR, standalone supportive; denominator not confirmed
# v3.3 (audit item 1): Tier 3 PCSK9 pool = 6 registry SAE count-derived RRs; the ODYSSEY OUTCOMES published HR is listed separately, never pooled with them
t3p = T[T.role == "tier3_supportive_PCSK9_pool"]; assert len(t3p) == 6 and (t3p.effect_type == "RR").all() and "ODYSSEY OUTCOMES" not in set(t3p.trial_or_stratum)
res["TIER3:PCSK9i_SAE_RR"] = pool(t3p); print(f"PCSK9i Tier 3 SAE RR pool (6 trials): {fmt(res['TIER3:PCSK9i_SAE_RR'])}")
t3h = T[(T.role == "tier3_supportive") & (T.analysis == "HCN4")]; assert len(t3h) == 3
res["TIER3:HCN4_SAE_RR"] = pool(t3h); print(f"Ivabradine Tier 3 SAE RR pool (3 trials): {fmt(res['TIER3:HCN4_SAE_RR'])}")
rec = T[T.role == "secondary_Recurrent"]; assert {"SMAC-AF", "META-AF", "CAPRAF (candesartan after cardioversion)"} <= set(rec.trial_or_stratum) and len(rec) == 9
assert set(T[T.analysis == "Recurrent:SGLT2i"].effect_type) == {"HR", "RR"}   # DARE-AF HR 0.97 and Lian 2025 RR 0.44: reported singly, never pooled
print("\nRecurrent-AF stratum (not triangulated; per trial):")
for _, r in rec.iterrows(): print(f"  {r.trial_or_stratum:40s} {r.estimate:.2f} ({r.ci_lo:.2f}-{r.ci_hi:.2f})")
# ---------------- 3b. secondary strata pools (Scopus final fold-in, 13 Dec 2026) ----------------
SECR = []
print("\nSecondary strata pools (REML; modified HK; not triangulated):")
for role in ("secondary_POAF", "secondary_Recurrent"):
    for a, d in T[T.role == role].groupby("analysis", sort=False):
        if d.effect_type.nunique() > 1:   # v3.3: never pool HR with RR; pool the RR trials and list the others singly
            for _, x in d[d.effect_type != "RR"].iterrows():
                res[f"SEC_single:{a}:{x.trial_or_stratum}"] = pool(d.loc[[_]]); NOT_POOLED[f"SEC:{a}"] = "HR and RR not combined; " + x.trial_or_stratum + " (" + x.effect_type + ") listed separately"
                print(f"  {a}: {x.trial_or_stratum} ({x.effect_type}) listed separately: {fmt(res[f'SEC_single:{a}:{x.trial_or_stratum}'])}")
            d = d[d.effect_type == "RR"]
            if len(d) < 2:
                for _, x in d.iterrows(): res[f"SEC_single:{a}:{x.trial_or_stratum}"] = pool(d.loc[[_]]); print(f"  {a}: {x.trial_or_stratum} (RR) listed separately, no pool")
                continue
        m = pool(d); res["SEC:" + a] = m
        N = int(np.nansum(pd.to_numeric(d.N_participants, errors="coerce").fillna(pd.to_numeric(d.n_drug, errors="coerce").fillna(0) + pd.to_numeric(d.n_control, errors="coerce").fillna(0))))
        SECR.append(dict(stratum=role, analysis=a, k=m["k"], trials="; ".join(d.trial_or_stratum), N=N, est=round(m["est"], 3), lo=round(m["lo"], 3), hi=round(m["hi"], 3), I2=round(m["I2"]), HK_lo=None if m["k"] == 1 else round(m["HK_lo"], 2), HK_hi=None if m["k"] == 1 else round(m["HK_hi"], 2)))
        print(f"  {a:24s} N={N:6d} {fmt(m)}")
# v3.4 (audit item 4): of the eight colchicine POAF trials in the pool, seven are recomputed from published arm counts and one (on-pump CABG, Iran; PMID 42132185)
# enters with its published RR and CI because no arm counts are reported. Sensitivity: the seven count-based trials only.
_pc = T[(T.analysis == "POAF:Colchicine") & (T.effect_type == "RR")]; _cnt = _pc[_pc.events_drug.notna() & _pc.events_control.notna()]
assert len(_pc) == 8 and len(_cnt) == 7 and set(_pc.trial_or_stratum) - set(_cnt.trial_or_stratum) == {"Colchicine on-pump CABG (Iran)"}, (len(_pc), len(_cnt))
res["SEC_sens_countsOnly:POAF:Colchicine"] = pool(_cnt); _cs = res["SEC_sens_countsOnly:POAF:Colchicine"]
print("  POAF colchicine, seven count-based trials (published-RR trial removed):", fmt(_cs), "| all eight:", fmt(res["SEC:POAF:Colchicine"]))
SECR.append(dict(stratum="sensitivity", analysis="POAF:Colchicine, seven count-based trials (published-RR trial removed)", k=_cs["k"], trials="; ".join(_cnt.trial_or_stratum), N=int(_cnt.N_participants.sum()) if _cnt.N_participants.notna().all() else int(np.nansum(_cnt.n_drug + _cnt.n_control)), est=round(_cs["est"], 3), lo=round(_cs["lo"], 3), hi=round(_cs["hi"], 3), I2=round(_cs["I2"]), HK_lo=round(_cs["HK_lo"], 2), HK_hi=round(_cs["HK_hi"], 2)))
# v3.0 pre-fold-in regression: the 8 original colchicine POAF trials must still give 0.72 (0.59-0.87), HK 0.57-0.90
# v3.3: the v3.0 8-trial regression pool contained the COP-AF pilot adjusted HR among RRs; it is no longer computed (documented in the README history)
old4 = T[(T.analysis == "POAF:Beta-blocker") & ~T.trial_or_stratum.str.startswith(("Lucio", "Khuri"))]; assert len(old4) == 4
assert [round(pool(old4)[x], 2) for x in ("est", "lo", "hi")] == [0.51, 0.29, 0.90]
# Khuri 1987 fold-in (14 Dec 2026, approved by Prof. Shi): pre-fold-in 5-trial beta-blocker POAF pool must still give 0.51 (0.32-0.80), HK 0.27-0.97;
# new 6-trial pool (adds Khuri 1987 nadolol, AF/flutter 8/67 vs 16/74 derived from reported 12% vs 22%) = 0.52 (0.36-0.77), I2 60%, HK 0.32-0.87
old5 = T[(T.analysis == "POAF:Beta-blocker") & ~T.trial_or_stratum.str.startswith("Khuri")]; assert len(old5) == 5
assert [round(pool(old5)[x], 2) for x in ("est", "lo", "hi", "HK_lo", "HK_hi")] == [0.51, 0.32, 0.80, 0.27, 0.97]
bb6 = res["SEC:POAF:Beta-blocker"]; assert bb6["k"] == 6
assert [round(bb6[x], 2) for x in ("est", "lo", "hi", "HK_lo", "HK_hi")] + [round(bb6["I2"])] == [0.52, 0.36, 0.77, 0.32, 0.87, 60], bb6
res["SEC_sens_noKhuri:POAF:Beta-blocker"] = pool(old5)
print("  POAF beta-blocker excluding Khuri 1987 (arm counts derived from percentages):", fmt(res["SEC_sens_noKhuri:POAF:Beta-blocker"]))
print("  Khuri 1987 fold-in: POAF beta-blocker 0.51 (0.32-0.80) k=5 I2=68% HK 0.27-0.97 -> 0.52 (0.36-0.77) k=6 I2=60% HK 0.32-0.87")
# Liang 2026 sensitivity (RoB 2 high: randomised vs retrospective inconsistency)
rc = T[T.analysis.isin(["Recurrent:Colchicine", "Recurrent:Colchicine_designunconfirmed"])]; assert len(rc) == 2  # v3.1: Liang 2026 sensitivity-only
res["SEC_sens_noLiang:Recurrent:Colchicine"] = pool(rc[~rc.trial_or_stratum.str.startswith("Liang")])
res["SEC_sens_withLiang:Recurrent:Colchicine"] = safe_pool(rc, "SEC_sens_withLiang:Recurrent:Colchicine")   # v3.3: outcome definitions differ (composite AF/AT/AFL vs AF) -> not pooled
print("  Recurrent colchicine (primary; Liang 2026 excluded, design unconfirmed):", fmt(res["SEC_sens_noLiang:Recurrent:Colchicine"])); print("  Recurrent colchicine sensitivity INCLUDING Liang 2026:", fmt(res["SEC_sens_withLiang:Recurrent:Colchicine"]))
_wl = res["SEC_sens_withLiang:Recurrent:Colchicine"]
if _wl is not None: SECR.append(dict(stratum="sensitivity", analysis="Recurrent:Colchicine including Liang 2026 (design unconfirmed)", k=2, trials="; ".join(rc.trial_or_stratum), N=360, est=round(_wl["est"], 3), lo=round(_wl["lo"], 3), hi=round(_wl["hi"], 3), I2=round(_wl["I2"]), HK_lo=round(_wl["HK_lo"], 2), HK_hi=round(_wl["HK_hi"], 2)))
SECR.append(dict(stratum="sensitivity", analysis="POAF:Beta-blocker excluding Khuri 1987", k=5, trials="; ".join(old5.trial_or_stratum), N=894, est=round(res["SEC_sens_noKhuri:POAF:Beta-blocker"]["est"], 3), lo=round(res["SEC_sens_noKhuri:POAF:Beta-blocker"]["lo"], 3), hi=round(res["SEC_sens_noKhuri:POAF:Beta-blocker"]["hi"], 3), I2=round(res["SEC_sens_noKhuri:POAF:Beta-blocker"]["I2"]), HK_lo=round(res["SEC_sens_noKhuri:POAF:Beta-blocker"]["HK_lo"], 2), HK_hi=round(res["SEC_sens_noKhuri:POAF:Beta-blocker"]["HK_hi"], 2)))
pd.DataFrame(SECR).to_csv(OUT("secondary_strata_pools_v33.csv"), index=False)
sa = T[T.role == "standalone_incident_AF"]; assert set(sa.trial_or_stratum) >= {"VA-HIT", "Malidze 2025 (colchicine, chronic CAD; Georgia)"}
# ---------------- 4. regression checks vs v2.9 ----------------
def chk(key, est, lo, hi, hk=None):
    m = res[key]; got = [round(m["est"], 2), round(m["lo"], 2), round(m["hi"], 2)]
    if hk: got += [round(m["HK_lo"], 2), round(m["HK_hi"], 2)]
    want = [est, lo, hi] + (list(hk) if hk else []); assert got == want, f"{key}: {got} != {want}"; return True
checks = [chk("RCT:BP", 0.76, 0.62, 0.94, (0.54, 1.07)), chk("RCT:BP_per10", 0.83, 0.71, 0.97, (0.62, 1.11)), chk("RCT:BP_noSPRINT", 0.79, 0.58, 1.08),
          chk("RCT:BP_noCardio-Sis", 0.80, 0.64, 0.99), chk("RCT:MRA_FINE-HEART", 0.83, 0.71, 0.97), chk("RCT:MRA_HFrEF", 0.62, 0.43, 0.90),
          chk("MR_li2024_publishedCI:PCSK9", 0.80, 0.59, 1.07, (0.12, 5.43)), chk("MR_li2024_publishedCI:HMGCR", 1.11, 1.01, 1.22, (0.61, 2.03)),
          chk("MR_strict:TSH-lower", 1.15, 1.11, 1.19)]
print(f"\nRegression checks vs v2.9 values: {sum(checks)}/{len(checks)} PASS")
# ---------------- 5. robustness matrix ----------------
# v3.3: column (a) MR is the primary (strict) estimate for every class (full-text-verified AND cohort-independent AND unit-consistent); SGLT2 is not pooled.
# v3.2 (15 Dec 2026): for TSH the REML MR column (a) shows the strict cohort-independent pool (MR-154 + MR-182), as the primary estimate; the three-study v2.9 candidate pool (MR_v29pool:TSH-lower, 1.15) stays in the results and in the S5 sensitivity table
PAIRS = [("Intensive BP lowering", "RCT:BP", "MR_strict:SBP-drug-target", "RCT:BP_ECG_only", "SBP-drug-target"),
         ("Genome-wide SBP (directional contrast; MR-140 and MR-143 share UKB and AFGen, not pooled)", None, "MR_strict:SBP-genome-wide", None, "SBP-genome-wide"),
         ("MRA / finerenone", "RCT:MRA_FINE-HEART", "MR_strict:MRA", "RCT:MRA_FINE-HEART", "MRA"),
         ("MRA HFrEF summary (supportive)", "RCT:MRA_HFrEF", None, None, None),
         ("SGLT2i", "RCT:SGLT2i", "MR_strict:SGLT2", None, "SGLT2"), ("GLP-1RA", "RCT:GLP1RA", "MR_strict:GLP1R", None, "GLP1R"),
         ("PCSK9i", "RCT:PCSK9i", "MR_strict:PCSK9", None, "PCSK9"), ("Statin / HMGCR", "RCT:Statin", "MR_strict:HMGCR", None, "HMGCR"),
         ("RAS inhibition: ACE gene", "RCT:RAS", "MR_strict:ACE-gene", None, "ACE-gene"), ("RAS inhibition: AGTR1 gene", "RCT:RAS", "MR_strict:AGTR1-gene", None, "AGTR1-gene"), ("Thyroid / TSH-lowering", "RCT:Thyroid", "MR_strict:TSH-lower", None, "TSH-lower"),
         ("PPARG gene (TZD target)", None, "MR_strict:PPARG-gene", None, "PPARG-gene"), ("RXRB gene (PPARG heterodimer partner)", None, "MR_strict:RXRB-gene", None, "RXRB-gene"), ("HCN4 / ivabradine (positive control)", None, "MR_strict:HCN4", None, "HCN4")]
def cell(m, hk=False):
    if m is None: return "NA"
    if hk: return "k=1 (HK not applicable)" if m["k"] == 1 else f"{m['est']:.2f} ({m['HK_lo']:.2f}-{m['HK_hi']:.2f})"
    return f"{m['est']:.2f} ({m['lo']:.2f}-{m['hi']:.2f}) k={m['k']}"
def excl(m, hk=False):
    if m is None: return "NA"
    lo, hi = (m["HK_lo"], m["HK_hi"]) if (hk and m["k"] > 1) else (m["lo"], m["hi"]); return "yes" if (hi < 1 or lo > 1) else "no"
RAV = ("RCT:SGLT2i", "RCT:GLP1RA", "RCT:Statin", "RCT:RAS")   # Raveendra et al. indication strata: shown as published; the re-pooled value is an exploratory sensitivity
def strata_cell(rk):
    d = prim[prim.analysis == rk.split(":", 1)[1]]
    return "; ".join(f"{s.split(' (')[0]} {e:.2f} ({lo:.2f}-{hi:.2f})" for s, e, lo, hi in zip(d.trial_or_stratum, d.estimate, d.ci_lo, d.ci_hi))
RM = []
for name, rk, mk, dk, cls in PAIRS:
    r, m = res.get(rk) if rk else None, res.get(mk) if mk else None
    s, ft = (res.get(f"MR_strict:{cls}"), res.get(f"MR_fulltext:{cls}")) if cls else (None, None)
    d = res.get(dk) if dk else None
    dirn = "NA" if (r is None or m is None) else ("concordant" if (r["est"] < 1) == (m["est"] < 1) else "discordant")
    RM.append(dict(strategy=name, RCT_indication_strata_as_published=(strata_cell(rk) if rk in RAV else "NA"), a_REML_RCT=(cell(r) + " [re-pooled strata, exploratory]" if rk in RAV else cell(r)), a_REML_MR=cell(m), a_RCT_CI_excludes_1=excl(r), a_MR_CI_excludes_1=excl(m),
                   b_modHK_RCT=cell(r, True), b_modHK_MR=cell(m, True), b_RCT_HK_excludes_1=excl(r, True), b_MR_HK_excludes_1=excl(m, True),
                   c_strict_cohort_independent_MR=(f"not pooled; three estimates {decisions[cls]['range']} (k={len(decisions[cls]['candidates'])})" if (cls in NO_SINGLE_REP and s is None) else cell(s)), c_strict_mode=decisions.get(cls, {}).get("mode", "NA") if cls else "NA", c_MR_excludes_1=excl(s),
                   d_adjudicated_or_studyECG_RCT=cell(d) if d else "none available", d_excludes_1=excl(d) if d else "NA",
                   e_fulltext_verified_MR=cell(ft), e_excludes_1=excl(ft), direction_REML=dirn,
                   minimal_rule_met_REML=("yes" if dirn == "concordant" and "yes" in (excl(r), excl(m)) else "no"),
                   minimal_rule_met_HK=("yes" if dirn == "concordant" and "yes" in (excl(r, True), excl(m, True)) else "no"),
                   both_sources_exclude_1_REML=("yes" if excl(r) == excl(m) == "yes" else "no")))
pd.DataFrame(RM).to_csv(OUT("robustness_matrix_v33.csv"), index=False)
print("\nROBUSTNESS MATRIX"); print(pd.DataFrame(RM)[["strategy", "a_REML_RCT", "a_REML_MR", "b_modHK_RCT", "c_strict_cohort_independent_MR", "d_adjudicated_or_studyECG_RCT", "e_fulltext_verified_MR", "minimal_rule_met_REML", "minimal_rule_met_HK"]].to_string())
json.dump(dict(settings=dict(unit_rule=UNIT_RULE, li2024_se=LI2024_SE), li2024=LI2024, results={k: v for k, v in res.items() if v is not None}, strict_decisions=decisions, not_pooled=NOT_POOLED, abstract_only_in_dataset=sorted(ABSTRACT_ONLY & set(MR.study_id))),
          open(OUT("v33_results.json"), "w"), indent=1, default=float)
EXP_EMPTY = pd.DataFrame(columns=["key", "k", "estimate", "ci_lo", "ci_hi", "I2_pct", "HK_lo", "HK_hi"])
# ---------------- 6. pinned v3.0 expected values (replaces the v2.9 legacy expected_manuscript_values.csv; 14 Dec 2026) ----------------
EXP = pd.read_csv(os.path.join(HERE, f"expected_manuscript_values_v33{PSFX}.csv"), dtype=str, keep_default_na=False) if DEFAULT else EXP_EMPTY
def _f(x): return "" if (x is None or (isinstance(x, float) and math.isnan(x))) else "%.2f" % x
_bad = []
for _, e in EXP.iterrows():
    m = res[e.key]; got = [str(m["k"]), _f(m["est"]), _f(m["lo"]), _f(m["hi"]), "%d" % round(m["I2"]), _f(m["HK_lo"]), _f(m["HK_hi"])]
    want = [str(e.k), str(e.estimate), str(e.ci_lo), str(e.ci_hi), str(e.I2_pct), str(e.HK_lo), str(e.HK_hi)]
    if got != want: _bad.append((e.key, got, want))
assert not _bad, _bad
PIN(all(k in set(EXP.key) for k in res if res[k] is not None), "result keys missing from expected_manuscript_values_v33.csv")
for _k, _want in { "SEC:POAF:Beta-blocker": (6, "0.52", "0.36", "0.77"), "SEC:POAF:SGLT2i": (3, "0.91", "0.64", "1.29"), "RCT:BP": (4, "0.76", "0.62", "0.94")}.items():
    _m = res[_k]; assert (_m["k"], _f(_m["est"]), _f(_m["lo"]), _f(_m["hi"])) == _want, (_k, _m)
print(f"\nPinned expected values (expected_manuscript_values_v33{PSFX}.csv): {len(EXP)}/{len(EXP)} PASS")
print("\nAll v3.0-v3.3 assertions passed.")

# ---------------- 7. v3.1 estimator sensitivity (DerSimonian-Laird, Paule-Mandel, REML; each with and without modified Hartung-Knapp) ----------------
def tau2_dl(y, v):
    w = 1 / v; k = len(y); mu = np.sum(w * y) / np.sum(w); Q = np.sum(w * (y - mu) ** 2); C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    return max(0.0, (Q - (k - 1)) / C)
def tau2_pm(y, v):
    k = len(y)
    def f(t2):
        w = 1 / (v + t2); mu = np.sum(w * y) / np.sum(w); return np.sum(w * (y - mu) ** 2) - (k - 1)
    if f(0) <= 0: return 0.0
    hi = 1.0
    while f(hi) > 0: hi *= 2
    return optimize.brentq(f, 0, hi)
def meta_est(y, se, method, hk):
    v = se ** 2; k = len(y); t2 = {"DL": tau2_dl, "PM": tau2_pm, "REML": tau2_reml}[method](y, v)
    w = 1 / (v + t2); mu = float(np.sum(w * y) / np.sum(w)); s = math.sqrt(1 / np.sum(w)); c = Z
    if hk:
        q = float(np.sum(w * (y - mu) ** 2) / (k - 1)); s = s * math.sqrt(max(q, 1.0)); c = stats.t.ppf(0.975, k - 1)
    return math.exp(mu), math.exp(mu - c * s), math.exp(mu + c * s), t2
def _ex1(txt):
    lo, hi = txt.split("(")[1].rstrip(")").split("-"); return "yes" if (float(lo) > 1 or float(hi) < 1) else "no"
ER = []; SKIP = []
for key in sorted(res):
    m = res[key]
    if m is None or m["k"] < 2: continue
    if id(m) not in RAW: SKIP.append(key); continue
    y, se = RAW[id(m)]
    row = dict(analysis=key, k=m["k"], I2_pct=round(m["I2"]))
    for meth in ("REML", "DL", "PM"):
        for hk in (False, True):
            e, lo, hi, t2 = meta_est(y, se, meth, hk); lab = meth + ("+HK" if hk else "")
            row[lab] = f"{e:.2f} ({lo:.2f}-{hi:.2f})"
            if not hk: row["tau2_" + meth] = round(t2, 4)
    assert row["REML"] == f"{m['est']:.2f} ({m['lo']:.2f}-{m['hi']:.2f})", (key, row["REML"])
    assert row["REML+HK"] == f"{m['est']:.2f} ({m['HK_lo']:.2f}-{m['HK_hi']:.2f})", (key, row["REML+HK"])
    row["CI_excl_1_REML/DL/PM"] = "/".join(_ex1(row[c]) for c in ("REML", "DL", "PM"))
    row["CI_excl_1_HK_REML/DL/PM"] = "/".join(_ex1(row[c]) for c in ("REML+HK", "DL+HK", "PM+HK"))
    ER.append(row)
ERD = pd.DataFrame(ER); ERD.to_csv(OUT("estimator_sensitivity_v33.csv"), index=False)
_pin = {}
_EF = os.path.join(HERE, f"expected_estimator_values_v33{PSFX}.csv")
EPIN = pd.read_csv(_EF, dtype=str, keep_default_na=False) if (DEFAULT and os.path.exists(_EF)) else None
_eb = []
for k_, d_ in _pin.items():
    r_ = ERD[ERD.analysis == k_].iloc[0]
    for c_, w_ in d_.items():
        if r_[c_] != w_: _eb.append((k_, c_, r_[c_], w_))
if EPIN is not None:
    _m = ERD.astype(str).set_index("analysis")
    assert len(EPIN) == len(ERD), "estimator table row count changed"
    for _, e in EPIN.iterrows():
        for c_ in ("REML", "REML+HK", "DL", "DL+HK", "PM", "PM+HK"):
            if _m.loc[e.analysis, c_] != e[c_]: _eb.append((e.analysis, c_, _m.loc[e.analysis, c_], e[c_]))
assert not _eb, _eb
print(("skipped (no raw arrays): " + ", ".join(SKIP)) if SKIP else "all pooled k>=2 analyses covered"); print(f"\nESTIMATOR SENSITIVITY (DL/PM/REML +/- modified HK): {len(ERD)} pooled analyses (k>=2) -> estimator_sensitivity_v33.csv; pinned " + (f"{len(EPIN)}x6" if EPIN is not None else "0") + " values PASS")
print("All assertions passed.")
