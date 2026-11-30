# variants.py 

import re
from collections import defaultdict



AA = "ACDEFGHIKLMNPQRSTVWY"


FLT3_ITD_EXAMPLES = ["D600_L601insFREYEYD", "E598_Y599insDPFREYEY", "Y591_V592insVDFREYEY", "F594_D600dup"]

# Datenbankeintrag form erkennen
RE_SPECIFIC = re.compile(r"^[A-Z]\d+(?:_[A-Z]\d+)?(?:[A-Z*]|del|dup|ins[A-Z]+|delins[A-Z]+|fs\*?\d*|[A-Z]fs\*?\d*)$", re.I)
RE_POSITION = re.compile(r"^[A-Z]\d+$", re.I)
RE_EXON = re.compile(r"^exon_?(\d+)(.*)$", re.I)
RE_FUSION_PAIR = re.compile(r"^([A-Z0-9]+)-([A-Z0-9]+)_?fusions?$", re.I)

# ordnet jedem datenbankeintrag eine kategorie zu
def classify_kb_variant(variant: str) -> str:
    v = str(variant).strip().replace(" ", "_")
    vl = v.lower()
    if vl in ("wildtype", "wild_type", "wt"):
        return "WT"
    if vl == "amplification":
        return "AMP"
    if vl == "deletion": 
        return "DEL"
    if vl in ("fusion", "fusions", "translocation") or RE_FUSION_PAIR.match(v) or re.search(r"cosf\d+", vl):
        return "FUSION"
    if vl in ("absent", "absence", "loss"):
        return "LOSS"
    if vl == "internal_tandem_duplication":
        return "ITD"
    if vl == "unspecified":
        return "UNSPEC"
    if vl in ("oncogenic_mutations", "gain-of-function_mutations", "activating_mutations", "oncogenic_mutation"):
        return "ONCOGENIC"
    if vl in ("truncating_mutations", "loss-of-function_mutations"):
        return "TRUNC"
    if RE_EXON.match(v):
        return "EXON"
    if RE_POSITION.match(v):
        return "POSITION"
    if RE_SPECIFIC.match(v):
        return "SPECIFIC"
    return "UNKNOWN"


def is_truncating(alt: str) -> bool: 
     a = alt.lower()
     return a.endswith("*") or "fs" in a or re.search(r"\*\d*$", a) is not None

def is_cnv_or_fusion(alt: str) -> bool: 
     return alt.lower() in ("amplification", "deletion", "fusion")



def exon_info(v):
    m = RE_EXON.match(v)
    rest = m.group(2).lower()
    if "splice" in rest or "skipping" in rest:
        kind = "splice"
    elif "del" in rest:
        kind = "del"
    elif "ins" in rest or "dup" in rest:
        kind = "ins"
    else:
        kind = "any"
    return int(m.group(1)), kind



def alt_kind(alt):
    a = alt.lower()
    if "del" in a and "fs" not in a:
        return "del"
    if "ins" in a or "dup" in a:
        return "ins"
    return "other"


def start_pos(alt):
    m = re.match(r"^[A-Z](\d+)", alt, re.I)
    return int(m.group(1)) if m else None

class Variant: 
    __slots__ = ("gene", "alt")
                 
    def __init__(self, gene:str, alt: str):
        self.gene, self.alt = gene, alt

    @property
    def text(self):
        return f"{self.gene}${self.alt}"

    @property
    def genes(self):
        return self.gene.upper().split("_") if self.alt.lower() == "fusion" else [self.gene.upper()]

    def __hash__(self):
        return hash(self.text)

    def __eq__(self, other):
        return self.text == other.text


# sammelt Inofs zu Genen, etc -> wird für Bsp Erstellung & Abgleich gebraucht
class VariantWorld: 
    def __init__(self, cgc_genes, oncogenes, tsgs, fusion_genes, kb_frames, rng):
        self.cgc_genes, self.oncogenes, self.tsgs, self.fusion_genes = cgc_genes, oncogenes, tsgs, fusion_genes
        self.rng = rng
        self.hotspots = defaultdict(set)
        self.genes_with = defaultdict(set)
        self.exon_ranges = {}
        for df in kb_frames: 
            if df.empty:
                continue
            for g, v in zip(df["GENE"].str.upper(), df["VARIANT"]):
                cat = classify_kb_variant(v)
                self.genes_with[cat].add(g)
                if cat == "SPECIFIC" and v != "?":
                     self.hotspots[g].add(v)
        self.kb_genes = set().union(*self.genes_with.values()) if self.genes_with else set()

    def random_truncating(self) -> str: 
        pos = self.rng.randint(30, 1800)
        ref = self.rng.choice(AA)
        if self.rng.random() < 0.5:
            return f"{ref}{pos}*"
        return f"{ref}{pos}{self.rng.choice(AA)}fs*{self.rng.randint(2, 40)}"

    def random_missense(self) -> str:
        ref = self.rng.choice(AA)
        alt = self.rng.choice([a for a in AA if a != ref])
        return f"{ref}{self.rng.randint(10, 1500)}{alt}"

    def fusion_text(self, gene: str, partner: str | None = None) -> str:
        g = gene.upper()
        if partner: 
            p = partner.upper()
            if g in self.fusion_genes and p in self.fusion_genes:
                    return f"{p}_{g}"
            return p if p in self.fusion_genes and g not in self.fusion_genes else g
        return g

    def concretize(self, gene:str, variant: str) -> Variant | None:
        g = gene.upper()
        v = str(variant).strip().replace(" ", "_")
        cat = classify_kb_variant(v)      
        if cat == "SPECIFIC":
            return Variant(g, v)
        if cat == "POSITION":
            pool = [h for h in self.hotspots.get(g, ()) if h.upper().startswith(v.upper()) and not h[len(v):len(v) + 1].isdigit()]
            if pool: 
                return Variant(g, self.rng.choice(sorted(pool)))
            ref = v[0].upper()
            return Variant(g, v + self.rng.choice([a for a in AA if a != ref]))
        if cat == "UNSPEC":
            pool = sorted(self.hotspots.get(g, ()))
            if pool and self.rng.random() < 0.5:
                return Variant(g, self.rng.choice(pool))
            return Variant(g, self.random_missense())
        if cat == "ONCOGENIC":
            pool = sorted(self.hotspots.get(g, ()))
            if pool and (g not in self.tsgs or self.rng.random() < 0.6): 
                return Variant(g, self.rng.choice(pool))
            if g in self.tsgs:
                return Variant(g, self.random_truncating())
            return None
        if cat == "TRUNC":
            return Variant(g, self.random_truncating())
        if cat == "AMP":
            return Variant(g, "amplification")
        if cat == "DEL":
            return Variant(g, "deletion")
        if cat == "FUSION":
            m = RE_FUSION_PAIR.match(v)
            if m: 
                a,b = m.group(1).upper(), m.group(2).upper()
                partner = a if b == g else b
                return Variant(self.fusion_text(g, partner), "fusion")
            return Variant(self.fusion_text(g), "fusion")
        if cat == "EXON":
            n, kind = exon_info(v)
            r = self.exon_ranges.get((g, n))
            if r is None or kind == "splice":
                return None
            pool = sorted(h for h in self.hotspots.get(g, ())
                          if start_pos(h) and r[0] <= start_pos(h) <= r[1]
                          and kind in ("any", alt_kind(h)))
            if pool:
                return Variant(g, self.rng.choice(pool))
            p, ref = self.rng.randint(*r), self.rng.choice(AA)
            if kind == "del":
                return Variant(g, f"{ref}{p}_{self.rng.choice(AA)}{p + self.rng.randint(1, 5)}del")
            if kind == "ins":
                return Variant(g, f"{ref}{p}_{self.rng.choice(AA)}{p + 1}ins{''.join(self.rng.choices(AA, k=3 ))}")
            return Variant(g, f"{ref}{p}{self.rng.choice([a for a in AA if a != ref])}")
            
        if cat == "LOSS":
            if self.rng.random() < 0.5:
                return Variant(g, "deletion")
            return Variant(g, self.random_truncating())
        if cat == "ITD":
            return Variant(g, self.rng.choice(FLT3_ITD_EXAMPLES)) if g == "FLT3" else None
        return None

    def matches(self, pv: Variant, gene:str, variant: str) -> bool: 
        g = gene.upper()
        v = str(variant).strip().replace(" ", "_")
        cat = classify_kb_variant(v)      
        if g not in pv.genes: 
            return False
        alt = pv.alt
        if cat == "AMP":
            return alt.lower() == "amplification"
        if cat == "DEL":
            return alt.lower() == "deletion"
        if cat == "FUSION":
            if alt.lower() != "fusion":
                return False
            m = RE_FUSION_PAIR.match(v)
            if m and len(pv.genes) == 2: 
                return {m.group(1).upper(), m.group(2).upper()} == set(pv.genes)
            return True
        if cat == "LOSS":
            return alt.lower() == "deletion" or (not is_cnv_or_fusion(alt) and is_truncating(alt))
        if is_cnv_or_fusion(alt):
            return False
        if cat == "UNSPEC":
            return True
        if cat == "ITD":
            m = re.match(r"^[A-Z](\d+)_[A-Z](\d+)(ins|dup)", alt)
            return g == "FLT3" and m is not None and 570 <= int(m.group(1)) <= 630
        if cat == "SPECIFIC":
            return alt.lower() == v.lower()
        if cat == "POSITION":
            return alt.upper().startswith(v.upper()) and len(alt) > len(v) and not alt[len(v)].isdigit()
        if cat == "ONCOGENIC":
            return alt in self.hotspots.get(g, ()) or (g in self.tsgs and is_truncating(alt))
        if cat == "TRUNC":
            return is_truncating(alt)
        if cat == "EXON":
            n, kind = exon_info(v)
            r = self.exon_ranges.get((g, n))
            p = start_pos(alt)
            if r is None or p is None or kind == "splice" or not (r[0] <= p <= r[1]):
                return False
            return kind == "any" or kind == alt_kind(alt)
        if cat == "WT":
            return True
        return False

