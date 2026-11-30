# patients.py

# Pat. beispiele zusammenstellen

import re

from answers import build_rows
from knowledge_base import Group
from variants import Variant, VariantWorld, is_cnv_or_fusion


#Pat ID Erstellung 
def random_patient_id(rng, used: set) -> str: 
    while True:
        a, b = rng.randint(2300000, 2499999), rng.randint(2300000, 2499999)
        pid = f"Somatic_DNA{a}A1_01-DNA{b}A1_01"
        if pid not in used: 
            used.add(pid)
            return pid

def isoform_shadows(alt: str, rng) -> list[str]:
    m = re.match(r"^([A-Z])(\d+)([A-Z*].*)$", alt)
    if not m:
        return []
    ref, pos, rest = m.group(1), int(m.group(2)), m.group(3)
    out = []
    for _ in range(rng.randint(1, 3)):
        p = pos + rng.choice([-1, 1]) * rng.randint(27, 160)
        if p > 5:
            out.append(f"{ref}{p}{rest}")
    return out

def add_background(variants: list[Variant], world: VariantWorld, rng, n: int):
    safe_onc = sorted(world.oncogenes - world.genes_with["AMP"])
    safe_tsg = sorted(world.tsgs - world.genes_with["DEL"])
    safe_fus = sorted(world.fusion_genes - world.genes_with["FUSION"] - world.kb_genes)
    safe_mut = sorted(world.cgc_genes - world.kb_genes)
    present = {v.text for v in variants}
    for _ in range(n):
        r = rng.random()
        if r < 0.62 and safe_onc: 
            v = Variant(rng.choice(safe_onc), "amplification")
        elif r < 0.72 and safe_tsg: 
            v = Variant(rng.choice(safe_tsg), "deletion")
        elif r < 0.78 and safe_fus: 
            v = Variant(rng.choice(safe_fus), "fusion")
        elif safe_mut: 
            gene = rng.choice(safe_mut)
            alt = world.random_truncating() if rng.random() < 0.25 else world.random_missense()
            v = Variant(gene, alt)
            if rng.random() < 0.3:
                for s in isoform_shadows(alt, rng):
                    sv = Variant(gene, s)
                    if sv.text not in present:
                        variants.append(sv)
                        present.add(sv.text)

        else: 
            continue
        if v.text not in present:
            variants.append(v)
            present.add(v.text)

def background_count(rng) -> int: 
    r = rng.random()
    if r < 0.30:
        return rng.randint(0, 3)
    if r < 0.75:
        return rng.randint(4, 30)
    return rng.randint(31, 70)

def format_alterations(variants: list[Variant]) -> str:
    dels = sorted(v.text for v in variants if v.alt == "deletion")
    amps = sorted(v.text for v in variants if v.alt == "amplification")
    fus = [v.text for v in variants if v.alt == "fusion"]
    muts = sorted(v.text for v in variants if not is_cnv_or_fusion(v.alt))    
    return ",".join(dels + amps + fus + muts)

def build_user_prompt(patient_id: str, diseases: str, alterations: str) -> str: 
    if not alterations: 
        alterations = "No alterations found"
    return f"Patient ID: {patient_id}\nDisease: {diseases}\nAlterations: {alterations}"


def seed_group(g: Group, world: VariantWorld) -> list[VariantWorld] | None:
    out = []
    for gene, var in g.positives:
        pv = world.concretize(gene, var)
        if pv is None:
            return None
        out.append(pv)
    return out

#erstellt pat. & sein Ergebnis
def make_sample(ot, groups_by_ot, all_seedable, dindex, world, res_index, groups, args, rng, used_ids, stats):
    pid = random_patient_id(rng, used_ids)
    variants: list[Variant] = []

    on_pool = groups_by_ot.get(ot, [])
    if rng.random() < args.p_no_actionable or not on_pool:
        k_on = 0
    else: 
        k_on = rng.choice([1, 1, 1, 2, 2, 3])
    for g in rng.sample(on_pool, min(k_on, len(on_pool))):
        seeded = seed_group(g, world)
        if seeded: 
            variants.extend(seeded)
    if rng.random() < args.p_off_label and all_seedable:
        g = rng.choice(all_seedable)
        seeded = seed_group(g, world)
        if seeded: 
            variants.extend(seeded)

    if rng.random() < args.p_resistance: 
        e = res_index.sample(rng, {gg for v in variants for gg in v.genes})
        if e: 
            pv = world.concretize(e[0], e[1])
            if pv: 
                variants.append(pv)

    for v in list(variants):
        if not is_cnv_or_fusion(v.alt) and rng.random() < 0.2:
            for s in isoform_shadows(v.alt, rng):
                variants.append(Variant(v.gene, s))
    add_background(variants, world, rng, background_count(rng))

    variants = list({v.text: v for v in variants}.values())
    rows = build_rows(pid, ot, variants, groups, dindex, world, res_index, args, rng)
    stats["rows"] += len(rows)
    stats["rec_yes"] += sum(r["recommendation"] == "Yes" for r in rows)
    stats["resistant"] += sum(r["indicated_resistance"] == "Yes" for r in rows)
    stats["empty"] += int(not rows)
    return pid, variants, rows





