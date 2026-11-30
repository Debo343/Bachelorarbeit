# answer.py

from knowledge_base import Group, ResistanceIndex, cosmic_phase, drug_key, group_applies, group_satisfied, split_treatment_alternatives

# Erstellt ergebnis der patienten 


COLUMNS = [
    "#prompt", "treatment", "treatment_basis", "requirements", "approval_status", "applicable_diseases", "recommendation_for_patients_disease","indicated_resistance", "resistance_basis", "sources", "specificity", "note", "recommendation"
    ]


UNSPECIFIC_TREATMENT_NAMES = ("chemotherapy", "radiotherapy", "radiation", "surgery", "transplantation")


def selection_key(c) -> tuple:
    g = c["group"]
    return (evidence_rank(g)[0], dev_priority(g), 0 if g.kb == "oncokb" else 1, evidence_rank(g)[1], len(drug_key(c["treatment"])), c["tie"])

def approval_text(g: Group) -> str:
    if g.kb == "oncokb":
        return {1: "FDA approved", 2: "FDA approved (standard care)", 3: "Clinical evidence (Phase 2/3)", 4: "Preclinical/biological evidence"}.get(g.level, "Investigational")
    return g.status or "Investigational"

def dev_priority(g: Group) -> int: 
    if g.kb == "oncokb":
        return {1: 0, 2: 0, 3: 2, 4: 4}.get(g.level, 5)
    ph = cosmic_phase(g.status)
    return {5: 0, 4: 1, 3: 2, 2: 3, 1: 4}.get(ph, 5)

def evidence_rank(g: Group) -> tuple: 
        if g.kb == "oncokb":
            return (0 if g.level <= 2 else 2, g.level)
        return (1 if g.high else 3, g.level)


# Abgleichung pat Varianten gegen alle relevanten gruppen  
def collect_candidates(patient_ot, variants, groups, dindex, world, rng) -> dict: 
    candidates = {}
    variant_genes = sorted({g for pv in variants for g in pv.genes})

    relevant = {id(g): g for gene in variant_genes for g in groups.by_gene.get(gene, ())}
    relevant.update({id(g): g for g in groups.wt_only})
    for g in relevant.values():
        pos_genes = {gene.upper() for gene, _ in g.positives}
        on_label = group_applies(g, patient_ot, dindex)
        if not pos_genes and not on_label: 
            continue
        ok, basis = group_satisfied(g, variants, world)
        if not ok: 
            continue
        if not on_label and not g.high:
            continue

        if g.kb == "oncokb": 
            app_ids = dindex.ids_for_oncokb(g.names, patient_ot)
        else: 
            app_ids = dindex.ids_for_cosmic(g.cid, patient_ot)
        if not app_ids: 
            continue
        basis_txt = [pv.text for pv in basis]
        if not basis_txt: 
            basis_txt = [f"{gene.upper()}$wildtype" for gene, _ in g.absences]
        reqs = [f"{gene.upper()}$wildtype" for gene, _ in g.absences if f"{gene.upper()}$wildtype" not in basis_txt]
        for treatment in split_treatment_alternatives(g.drug_raw):
            key = drug_key(treatment)
            cand = candidates.get(key)
            entry = dict(group=g, treatment=treatment, on_label=on_label, basis=basis_txt, tie=rng.random(), reqs=reqs, app_ids=app_ids)
            if cand is None: 
                candidates[key] = entry
                entry["all_app"] = list(app_ids)
                entry["sources"] = {g.kb}
            else: 
                cand["all_app"] = list(dict.fromkeys(cand["all_app"] + app_ids))
                cand["sources"].add(g.kb)
                better = (on_label, -evidence_rank(g)[0], -evidence_rank(g)[1]) > \
                    (cand["on_label"], -evidence_rank(cand["group"])[0], -evidence_rank(cand["group"])[1])
                if better: 
                    entry["all_app"], entry["sources"] = cand["all_app"], cand["sources"]
                    candidates[key] = entry
    return candidates

def choose_candidates(candidates: dict, args) -> list:
    on = [c for c in candidates.values() if c["on_label"]]
    off = [c for c in candidates.values() if not c ["on_label"]]
    on.sort(key=selection_key)
    off.sort(key=selection_key)
    on_high = [c for c in on if c["group"].high]
    on_low = [c for c in on if not c ["group"].high][: args.max_low_evidence]
    chosen = (on_high + on_low)[: args.max_on_label] + off[: args.max_off_label]
    chosen = chosen[: args.max_rows]
    return chosen
    

# füllt alle 13 Spalten des json
def build_row(c, patient_ot, variants, world, res_index: ResistanceIndex) -> dict:
    
    g = c["group"]
    drugs = drug_key(c["treatment"])
    res_var = res_index.check(drugs, variants, world, basis=set(c["basis"]))
    resistant = res_var is not None
    app = c["all_app"]
    if c["on_label"]:
        app = [patient_ot] + [a for a in app if a != patient_ot]
    app = app[:3]
    sources = []
    if "oncokb" in c["sources"]:
        genes = sorted({gene.upper() for gene, _, _ in g.entries}) if g.kb == "oncokb" else \
        sorted({b.split("$")[0].split("_")[0] for b in c["basis"]})
        sources.append(f"https://www.oncokb.org/gene/{genes[0]}" if genes else "https://www.oncokb.org")
    if "cosmic" in c["sources"]:
        sources.append("https://cancer.sanger.ac.uk/cosmic")
    if g.kb == "oncokb":
        note = f"OncoKB level {g.level}."
    else: note = f"COSMIC Actionability rank {g.level} ({g.status})."
    if not c["on_label"]:
        note += " Evidence in other tumor type"
    if resistant: 
        note += f" Possible resistance due to {res_var.text}"
    tl = c["treatment"].lower()
    specifity = "No" if any(t in tl for t in UNSPECIFIC_TREATMENT_NAMES) else "Yes"
    return{
        "#prompt": "",
        "treatment": c["treatment"],
        "treatment_basis": ", ".join(c["basis"]), 
        "requirements": ", ".join(c["reqs"]) if c ["reqs"] else "None", 
        "approval_status": approval_text(g),
        "applicable_diseases": ",".join(app),
        "recommendation_for_patients_disease": "Yes" if c["on_label"] else "No",
        "indicated_resistance": "Yes" if resistant else "No", 
        "resistance_basis": res_var.text if resistant else "", 
        "sources": ", ".join(sources),
        "specificity": specifity,
        "note": note,
        "recommendation": "Yes" if (g.high and c["on_label"] and not resistant) else "No",
        }

# erstellt entgültige Zeile des Pat.
def build_rows(patient_id, patient_ot, variants, groups, dindex, world, res_index, args, rng) -> list[dict]:
    candidates = collect_candidates(patient_ot, variants, groups, dindex, world, rng)
    rows = [build_row(c, patient_ot, variants, world, res_index) for c in choose_candidates(candidates, args)]
    rows.sort(key=lambda r: 0 if r["recommendation"] == "Yes" else 1)
    if rows: 
        rows[0]["#prompt"] = patient_id
        for r in rows[1:]:
            r["#prompt"] = "same as above"
    return rows
