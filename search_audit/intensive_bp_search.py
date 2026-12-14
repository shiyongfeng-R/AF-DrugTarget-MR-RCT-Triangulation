#!/usr/bin/env python3
"""Dedicated intensive blood-pressure-lowering RCT search (v3.0 Step 1). Reproducible: PubMed E-utilities, Europe PMC REST, ClinicalTrials.gov API v2."""
import json, urllib.request, urllib.parse, xml.etree.ElementTree as ET, datetime, time, os
OUT = os.path.dirname(os.path.abspath(__file__))
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
BP = '("intensive blood pressure"[tiab] OR "intensive blood-pressure"[tiab] OR "intensive BP"[tiab] OR "blood pressure target"[tiab] OR "blood pressure targets"[tiab] OR "blood-pressure target"[tiab] OR "blood-pressure targets"[tiab] OR "systolic blood pressure target"[tiab] OR "systolic blood-pressure target"[tiab] OR "BP target"[tiab] OR "BP targets"[tiab] OR "intensive systolic"[tiab] OR "intensive antihypertensive"[tiab] OR "tight blood pressure control"[tiab] OR "strict blood pressure control"[tiab] OR "lower blood pressure target"[tiab] OR "intensive blood pressure control"[tiab] OR "intensive hypertension treatment"[tiab] OR "standard blood pressure"[tiab])'
AF = '("Atrial Fibrillation"[Mesh] OR "Atrial Flutter"[Mesh] OR "atrial fibrillation"[tiab] OR "atrial flutter"[tiab] OR "atrial arrhythmia"[tiab] OR "atrial arrhythmias"[tiab])'
NOTANIMAL = ' NOT ("Animals"[Mesh] NOT "Humans"[Mesh])'
EXTRA = '("tight control"[tiab] OR "usual control"[tiab] OR "intensive control"[tiab] OR "intensive lowering"[tiab] OR "intensive treatment"[tiab] OR "intensive versus standard"[tiab] OR "intensive vs standard"[tiab] OR "lower target"[tiab] OR "target systolic"[tiab] OR "systolic target"[tiab] OR "SBP target"[tiab] OR "SBP targets"[tiab] OR "more intensive"[tiab] OR "less than 120 mm Hg"[tiab] OR "<120 mm Hg"[tiab] OR "130 mm Hg"[tiab]) AND ("Hypertension"[Mesh] OR "Blood Pressure"[Mesh] OR "blood pressure"[tiab] OR "blood-pressure"[tiab])'
BP = "(" + BP + " OR (" + EXTRA + "))"
Q = {
 "PubMed_A_trials_any_outcome": BP + ' AND randomized controlled trial[pt]' + NOTANIMAL,
 "PubMed_B_AF_reporting": BP + ' AND (randomized controlled trial[pt] OR randomized[tiab] OR randomised[tiab] OR randomly[tiab]) AND ' + AF + NOTANIMAL,
}
EPMC_Q = '(ABSTRACT:"intensive blood pressure" OR ABSTRACT:"intensive blood-pressure" OR ABSTRACT:"blood pressure target" OR ABSTRACT:"intensive systolic" OR TITLE:"intensive blood pressure") AND (ABSTRACT:"atrial fibrillation" OR BODY:"atrial fibrillation") AND (PUB_TYPE:"Randomized Controlled Trial" OR ABSTRACT:randomized OR ABSTRACT:randomised)'
CTG_Q = {"query.intr": "intensive blood pressure OR blood pressure target OR intensive systolic blood pressure", "filter.overallStatus": "COMPLETED,ACTIVE_NOT_RECRUITING,TERMINATED", "query.term": "AREA[StudyType]INTERVENTIONAL AND AREA[DesignAllocation]RANDOMIZED"}
def get(u, data=None):
    for i in range(4):
        try:
            return urllib.request.urlopen(urllib.request.Request(u, data=data, headers={"User-Agent": "review-ehj-af/3.0"}), timeout=60).read()
        except Exception as e:
            time.sleep(2 + 2 * i); err = e
    raise err
def esearch(q):
    j = json.loads(get(E + "esearch.fcgi", urllib.parse.urlencode({"db": "pubmed", "term": q, "retmax": 10000, "retmode": "json"}).encode()))
    return j["esearchresult"]["idlist"]
def efetch(ids):
    recs = {}
    for i in range(0, len(ids), 200):
        x = ET.fromstring(get(E + "efetch.fcgi", urllib.parse.urlencode({"db": "pubmed", "id": ",".join(ids[i:i+200]), "retmode": "xml"}).encode()))
        for a in x.findall(".//PubmedArticle"):
            pm = a.findtext(".//PMID"); art = a.find(".//Article")
            title = "".join(art.find("ArticleTitle").itertext()) if art.find("ArticleTitle") is not None else ""
            ab = " ".join("".join(t.itertext()) for t in art.findall(".//AbstractText"))
            pts = [p.text for p in art.findall(".//PublicationType")]
            yr = a.findtext(".//PubDate/Year") or (a.findtext(".//PubDate/MedlineDate") or "")[:4]
            recs[pm] = dict(pmid=pm, title=title, abstract=ab, journal=a.findtext(".//Journal/ISOAbbreviation"), year=yr, pubtypes="|".join(pts),
                            nct="|".join(sorted({d.text for d in a.findall(".//DataBank/AccessionNumberList/AccessionNumber") if d.text and d.text.startswith("NCT")})))
        time.sleep(0.4)
    return recs
if __name__ == "__main__":
    ts = datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=13))).isoformat(timespec="seconds")
    hits = {k: esearch(q) for k, q in Q.items()}
    allids = sorted(set(sum(hits.values(), [])))
    recs = efetch(allids)
    for pm, r in recs.items():
        r["in_A"] = pm in hits["PubMed_A_trials_any_outcome"]; r["in_B"] = pm in hits["PubMed_B_AF_reporting"]
    ep = json.loads(get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({"query": EPMC_Q, "format": "json", "pageSize": 1000, "resultType": "lite"})))
    epr = [dict(source=x.get("source"), id=x.get("id"), pmid=x.get("pmid"), pmcid=x.get("pmcid"), title=x.get("title"), year=x.get("pubYear"), journal=x.get("journalTitle")) for x in ep.get("resultList", {}).get("result", [])]
    ctg, tok = [], None
    while True:
        p = dict(CTG_Q, pageSize=200, format="json"); 
        if tok: p["pageToken"] = tok
        j = json.loads(get("https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode(p)))
        for s in j.get("studies", []):
            ps = s["protocolSection"]; idm = ps["identificationModule"]
            ctg.append(dict(nct=idm["nctId"], acronym=idm.get("acronym"), title=idm.get("briefTitle"), status=ps["statusModule"].get("overallStatus"),
                            enrollment=ps.get("designModule", {}).get("enrollmentInfo", {}).get("count"), has_results=s.get("hasResults"),
                            conditions="|".join(ps.get("conditionsModule", {}).get("conditions", []))))
        tok = j.get("nextPageToken")
        if not tok: break
    json.dump(dict(run_timestamp_utc13=ts, pubmed_queries=Q, pubmed_counts={k: len(v) for k, v in hits.items()}, pubmed_unique=len(recs),
                   europepmc_query=EPMC_Q, europepmc_count=ep.get("hitCount"), ctgov_query=CTG_Q, ctgov_count=len(ctg),
                   pubmed_records=list(recs.values()), europepmc_records=epr, ctgov_records=ctg), open(os.path.join(OUT, "intensive_bp_raw_hits.json"), "w"), indent=1)
    print(ts, {k: len(v) for k, v in hits.items()}, len(recs), ep.get("hitCount"), len(ctg))
