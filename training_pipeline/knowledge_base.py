#knowledge_base.py

# Therapiegruppen & resistenzen aus Cosmic/oncokb
import re
from collections import Counter, defaultdict 
import pandas as pd 
from variants import Variant, VariantWorld
from diseases import DiseaseIndex

class Group: 
    __slots__ = ("kb", "row", "drug_raw", "entries", "level", "high", "status", "names", "cid", "seedable")
    
    def __init__(self, kb, row, drug_raw, entries, level, high, status, names=None, cid=None):
        self.kb, self.row, self.drug_raw, self.entries = kb, row, drug_raw, entries
        self.level, self.high, self.status = level, high, status
        self.names, self.cid = names or [], cid
        self.seedable = False

    @property
    def positives(self):
        return [(g,v) for g, v, a in self.entries if not a]

    @property
    def absences(self):
        return [(g, v) for g, v, a in self.entries if a]
    
    
class GroupIndex(list):
    def __init__(self, groups):
        super().__init__(groups)
        self.by_gene = defaultdict(list)
        self.wt_only = []
        for g in groups:
            genes = {gene.upper() for gene, _ in g.positives}
            if not genes: 
                self.wt_only.append(g)
            for gene in genes: 
                self.by_gene[gene].append(g)
    
    
def cosmic_is_high(rank, status: str) -> bool: 
    s = str(status).lower()
    approved = "approved" in s 
    return (rank == 1 and (approved or s in ("phase 3", "phase 4"))) or (rank == 2 and approved)

def cosmic_phase(status: str) -> int | None:
    s = str(status).lower()
    if "approved" in s or "admitted" in s: 
        return 5
    m = re.search(r"phase\s*(\d)", s)
    return int(m.group(1)) if m else None


def build_groups(oncokb: pd.DataFrame, cosmic: pd.DataFrame, dindex: DiseaseIndex, report: Counter) -> list[Group]:
    groups = []
    if not oncokb.empty: 
        for row_id, grp in oncokb.groupby("ROW"):
            first = grp.iloc[0]
            names = dindex.split_oncokb_disease(first.get("DISEASE", ""))
            if not names: 
                report["oncokb_unknown_disease"] += 1
                continue
            try: 
                level = int(float(first.get("SCORE")))
            except (TypeError, ValueError):
                report["oncokb_bad_score"] += 1
                continue
            entries = [(g, v, bool(a)) for g, v, a in zip(grp["GENE"], grp["VARIANT"], grp["ABSENCE"])]
            groups.append(Group("oncokb", row_id, first.get("DRUG_COMBINATION", ""), entries, level, level <= 2, None, names=names))

    if not cosmic.empty:
        for row_id, grp in cosmic.groupby("ROW"):
            first = grp.iloc[0]
            cid = str(first.get("CLASSIFICATION_ID", "")).strip()
            try: 
                rank = int(float(first.get("ACTIONABILITY_RANK", 4)))
            except (TypeError, ValueError):
                rank = 4
            status = str(first.get("DEVELOPMENT_STATUS", "")).strip()
            entries = [(g, v, bool(a)) for g, v, a in zip(grp["GENE"], grp["VARIANT"], grp["ABSENCE"])]
            groups.append(Group("cosmic", row_id, first.get("DRUG_COMBINATION", ""), entries, rank, cosmic_is_high(rank, status), status, cid=cid))
    return groups

def group_applies(g: Group, ot: str, dindex: DiseaseIndex) -> bool:
    if g.kb == "oncokb":
        return dindex.oncokb_applies(g.names, ot)
    return dindex.cosmic_applies(g.cid, ot)

def group_satisfied(g: Group, variants: list[Variant], world: VariantWorld):
    basis = []
    for gene, var in g.positives:
        hit = [pv for pv in variants if world.matches(pv, gene, var)]
        if not hit: 
            return False, []
        basis.append(hit[0])
    for gene, var in g.absences:
        if any(world.matches(pv, gene, var) for pv in variants):
            return False, []
    return True, basis


def split_treatment_alternatives(raw) -> list[str]:
    if raw is None or pd.isna(raw):
        return []
    text = re.sub(r"\([^)]*\)|\[[^\]]*\]|\{[^}]*\}", "", str(raw))
    out = []
    for seg in re.split(r",|\bor\b", text):
        drugs = [d.strip() for d in seg.split("+") if d.strip()]
        if drugs: 
            out.append(" + ".join(drugs))
    return out

def drug_key(treatment: str) -> frozenset:
    return frozenset(d.strip().lower() for d in treatment.split("+") if d.strip())

class ResistanceIndex:
    def __init__(self, oncokb_res: pd.DataFrame, cosmic_res: pd.DataFrame, tki: set, endocrine: set):
        self.entries = []
        for df in (oncokb_res, cosmic_res):
            if df.empty or "DRUG_COMBINATION" not in df.columns:
                continue
            sub = df[["GENE", "VARIANT", "DRUG_COMBINATION"]].dropna().drop_duplicates()
            for g, v, d in sub.itertuples(index=False):
                if str(v).strip() in ("?", "", "nan"):
                    continue
                for alt in split_treatment_alternatives(d):
                    self.entries.append((str(g).upper(), str(v), drug_key(alt)))
        self.tki, self.endocrine = tki, endocrine
        self.by_gene = defaultdict(list)
        for e in self.entries:
            self.by_gene[e[0]].append(e)

    def expand(self, drugs: frozenset) -> set: 
        out = set(drugs)
        if drugs & self.tki:
            out.add("tyrosine kinase inhibitor - ns")
        if drugs & self.endocrine:
            out.add("endocrine therapy")
        return out

    def check(self, drugs: frozenset, variants: list[Variant], world: VariantWorld, basis: set = frozenset()):
        expanded = self.expand(drugs)
        for pv in variants: 
            if pv.text in basis:
                continue
            for g in pv.genes:
                for gene, var, rdrugs in self.by_gene.get(g, ()):
                    if rdrugs and rdrugs.issubset(expanded) and world.matches(pv, gene, var):
                        return pv
        return None

    def sample(self, rng, genes_pref: set):
        pref = [e for e in self.entries if e[0] in genes_pref]
        pool = pref if pref and rng.random() < 0.7 else self.entries
        return rng.choice(pool) if pool else None