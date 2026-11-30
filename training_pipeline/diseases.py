#diseases.py

from collections import defaultdict 
import pandas as pd 

# Zuordnung von Oncotree Id, Oncokb Krankheitsname & Cosmic classification ID (mit mapping_dict_onco_cosmic.pkl)

UNSPECIFIC_DISEASE_NAMES = {"tissue", "all solid tumors", "all liquid tumors", "all tumors"}

class DiseaseIndex: 
    def __init__(self, disease_dict: dict, oncotree_names: dict, patient_mappings: pd.DataFrame | None):
        self.d = disease_dict
        self.ids = set(disease_dict.keys())
        self.onco_sets = {k: {x.strip() for x in str(v.get("ONCOTREE", "")).split(";") if x.strip()}
            for k, v in disease_dict.items()}
        self.cosmic_sets = {k: {x.strip() for x in str(v.get("COSMIC", "")).split(";") if x.strip()}
            for k, v in disease_dict.items()}


        self.name_to_ids = defaultdict(set)
        for k, s in self.onco_sets.items():
            for name in s: 
                if name not in self.ids:
                    self.name_to_ids[name].add(k)
        self.cosmic_to_ids = defaultdict(set)
        for k, s in self.cosmic_sets.items():
            for c in s: 
                self.cosmic_to_ids[c].add(k)


        self.display_name = {}
        if patient_mappings is not None and {"ONCOTREE", "ONCOTREE_NAME"}.issubset(patient_mappings.columns):
            for ot, nm in zip(patient_mappings["ONCOTREE"], patient_mappings["ONCOTREE_NAME"]):
                if pd.notna(ot) and pd.notna(nm):
                    self.display_name[str(ot).strip()]= str(nm).strip()
        for code, info in (oncotree_names or {}).items():
            if code in self.ids and code not in self.display_name and isinstance(info, dict) and info.get("name"):
                self.display_name[code]= str(info["name"]).strip()
        self._derive_missing_names()

        n_cosmic = max(len(self.ids), 1)
        self.pan_cancer_cosmic = {c for c, ids in self.cosmic_to_ids.items() if len(ids) > 0.3 * n_cosmic}

    def _owner(self, name):
        cands = self.name_to_ids.get(name, set())
        if not cands: 
            return None
        return min(cands, key=lambda k: (len(self.onco_sets[k]), k))

    def _derive_missing_names(self):
        owned = defaultdict(list)
        for name in self.name_to_ids:
            if name.lower() in UNSPECIFIC_DISEASE_NAMES:
                continue
            o = self._owner(name)
            if o: 
                owned[o].append(name)
        for code in self.ids:
            if code in self.display_name:
                continue
            cands = owned.get(code, [])
            if not cands: 
                continue
            specific = [c for c in cands if not c.endswith(" Cancer")]
            pick = sorted(specific or cands, key=lambda c: (-len(c), c))[0]
            self.display_name[code] = pick 

    def split_oncokb_disease(self, raw: str) -> list[str]:
        raw = str(raw).strip()
        if raw in self.name_to_ids:
            return [raw]
        parts = [p.strip() for p in raw.split(",") if p.strip()]
        return [p for p in parts if p in self.name_to_ids]

    def oncokb_applies(self, names: list[str], ot: str) -> bool:
        s = self.onco_sets.get(ot, set())
        return any(n in s for n in names)

    def cosmic_applies(self, cid: str, ot: str) -> bool: 
        return cid in self.cosmic_sets.get(ot, set())

    def ids_for_oncokb(self, names: list[str], patient_ot: str) -> list[str]:
        out = []
        for n in names:
            if n in self.onco_sets.get(patient_ot, set()):
                out.append(patient_ot)
            else: 
                o = self._owner(n)
                if o: 
                    out.append(o)
        return list(dict.fromkeys(out))
                
    def ids_for_cosmic(self, cid: list[str], patient_ot: str) -> list[str]:
        if self.cosmic_applies(cid, patient_ot):
                return [patient_ot]
        if cid in self.pan_cancer_cosmic:
                return[]
        cands = self.cosmic_to_ids.get(cid, set())
        if not cands: 
                return []
        return [min(cands, key=lambda k: (len(self.cosmic_sets[k]), k))]
                  
