# cosmic_reference.py

import pickle
import re

class cosmic_evaluator:
    def __init__(self):
        # Load the pickle file "mapping_dict_onco_cosmic.pkl" and save it as `onco_mapping`
        try:
            with open("/home/ukt.ad.local/kimastd1/Daten/mapping_dict_onco_cosmic.pkl", "rb") as f:
                self.onco_mapping = pickle.load(f)
        except FileNotFoundError:
            print("Error: mapping_dict_onco_cosmic.pkl file not found.")
            self.onco_mapping = {}
        except Exception as e:
            print(f"An error occurred while loading the pickle file: {e}")
            self.onco_mapping = {}

    def get_disease_translation(self, key):
        # Get the disease translation for the given key
        if key in self.onco_mapping:
            return self.onco_mapping[key]
        else:
            return None



#attributes:
#has disease dictionary 
#has cosmic df 
def filter_cosmic_diseases(disease):
    diseases = get_disease_translation()
    if not diseases: 
        return None
    cosmic_filtered = cosmic[cosmic["NCIT_ID"].isin(diseases)]
    return cosmic_filtered
    
def annotate_cosmic(gene, variant, cosmic):
    mask = (cosmic["GENE"] == gene) & (cosmic["VARIANT"] == variant) & cosmic["ABSENCE"] == "False"
    cosmic["MATCH"] = mask # if values are already True then they should be left as True
    return cosmic


    
def check_cosmic_snps(variants, disease, treatments, cosmic_diseases):
    cosmic_diseases["MATCH"] = False; # create a new column called MATCH and put all entries as False
    for variant in variants:
        gene = variant[0]
        variant = variant[1]

        cosmic_diseases = annotate_cosmic(gene, variant, cosmic_diseases)
    cosmic_diseases.groupby(["INDEX"]) #check if for all row in match ["MATCH"]
    #only keep those groups where all ["MATCH"] values are True
    cosmic_treatments = get_treatments(cosmic_diseases_filtered)
    cosmic_drugs = get_drugs(cosmic_treatments)
    
    return compare_diseases(cosmic_drugs, treatments)



multi_del_pattern = r'[A-Za-z]\d+\_[A-Za-z]\d+del'
single_del_pattern = r'[A-Za-z]\d+del'
ins_pattern = r'[A-Za-z]\d+\_[A-Za-z]\d+ins[A-Za-z]+$'
snp_pattern = r'^[A-Za-z]\d+[A-Za-z]$'
single_dup_pattern = r'[A-Za-z]\dup'
multi_dup_pattern = r'[A-Za-z]\d+\_[A-Za-z]\d+dup'


domain_dictionary = {
    "POLE": {
        "exonuclease_domain": {
            "location_start": 268,
            "location_end": 471
        }
    },
    "FGFR1": {
        "kinase_domain": {
            "location_start": 464,
            "location_end": 765
        }
    },
    "FGFR2": {
        "kinase_domain": {
            "location_start": 456,
            "location_end": 768
        }
    },
    "FGFR3": {
        "kinase_domain": {
            "location_start": 447,
            "location_end": 780
        }
    },
    "FLT3": {
        "tyrosine_kinase_domain": {
            "location_start": 610,
            "location_end": 943
        }
    },
    "CXCR4": {
        "cterm_del": {
            "location_start": 329,
            "location_end": 352
        }
    },
    "EGFR": {
        "Kinase Domain": {
            "location_start": 712,
            "location_end": 979
        }
    }
}



def create_variant_list_wildtype():
    return ["wildtype", "unspecified", "Oncogenic_Mutations"]

def create_variant_list_noncoding(resistance=False):
    variants = ["unspecified", "Oncogenic_Mutations"]
    return variants


def create_variant_list_snp(gene, variant, exon, isOncogenic, consequence):
    """
    This functon is meant to represent a SNP/short variant by all its possible representations
    in OncoKB/COSMIC:
    Examples include: Exon20, Exon20ins, Exon20_in-frame_insertions, Exon20_in-frame_deletions,
    internal_tandem_duplication, Internal_tandem_duplication, Exon20del, unspecified
    some variants are specified position specific hwoever the change doesnt matter e.g V600 -> allows V600E and V600F etc
    """
    valid_variants = []
    
    if variant is None:
        return []

    if gene is None:
        return []

    # 1. SNP: should match V600E and V600 -> remove last letter
    if re.match(snp_pattern, variant):
        valid_variants.append(variant[:-1])  # Remove last letter (e.g., V600E -> V600)
    
    # 2. SNP: should match exon variants
    if exon:
        valid_variants.append(f"Exon{exon}")
        
        # If the variant matches single deletion pattern or multi_del_pattern or consequence is "inframe_deletion"
        if re.match(single_del_pattern, variant) or re.match(multi_del_pattern, variant) or consequence == "inframe_deletion":
            valid_variants.append(f"Exon{exon}del")
            valid_variants.append(f"Exon_{exon}_in-frame_deletions")
        
        # If the variant matches insertion pattern or consequence is "inframe_insertion"
        if re.match(ins_pattern, variant) or consequence == "inframe_insertion":
            valid_variants.append(f"Exon{exon}ins")
            valid_variants.append(f"Exon_{exon}_in-frame_insertions")
        
        # If consequence is provided
        if consequence:
            valid_variants.append(f"Exon_{exon}_{consequence}")
            if "splice" in consequence.lower():
                valid_variants.append(f"Exon_{exon}_splice_mutations")

    # If the variant matches duplication patterns
    if re.match(single_dup_pattern, variant) or re.match(multi_dup_pattern, variant):
        valid_variants.append("internal_tandem_duplication")
        valid_variants.append("Internal_tandem_duplication")

    # If the variant is oncogenic
    if isOncogenic:
        valid_variants.append("Oncogenic_Mutations")
    
    # Add the consequence
    if consequence:
        valid_variants.append(consequence)
        

    if "*" in variant:
        valid_variants.append("Truncating_Mutations")

    
    if gene in domain_dictionary:
        locations = extract_integers(variant)

        domain_info = domain_dictionary[gene]
        for domain_name, coords in domain_info.items():
            start = coords["location_start"]
            end = coords["location_end"]
            
            if any(start < position < end for position in locations):
                valid_variants.append(domain_name)
    
    
    # Add the original variant
    valid_variants.append(variant)
    
    # Default unspecified entry
    valid_variants.append("unspecified")
    
    
    
    return list(set(valid_variants))

def extract_integers(s):
    return [int(match) for match in re.findall(r'\d+', s)]

def create_variant_list_fusion(gene_variant):
    """
    represent Fusions with two genes as gene_Fusion
    include random BRCA_FUSION specification(COSG1783, literally means unspecific fusion")
    """
    gene = gene_variant.split("$")[0]
    variants = gene_variant.split("$")[1]
    valid_variants = []
    valid_variants.append(f"{gene}$Fusion")
    valid_variants.append(f"{gene}$fusion")
    valid_variants.append(f"{gene}$?:?_COSF1783")
    genes = gene.split("_")
    if len(genes) == 2:
        gene1 = genes[0]
        gene2 = genes[1]
        valid_variants.append(f"{gene1}$Fusions")
        valid_variants.append(f"{gene2}$Fusions")
        valid_variants.append(f"{gene1}$fusions")
        valid_variants.append(f"{gene2}$fusions")
    return list(set(valid_variants))

def create_variant_list_cnv(gene, variant):
    """
    represent deletions as absent and "Deletion"
    """

    valid_variants = []

    if variant.lower() == "deletion":
        valid_variants.append("absent")
        valid_variants.append("Absent")
        valid_variants.append("Absence")
        valid_variants.append("absence")
        valid_variants.append("deletion")
        valid_variants.append("Deletion")

    if variant.lower() == "amplification":
        valid_variants.append("Amplification")
        valid_variants.append("amplification")

    
    valid_variants.append(variant)
    gene_variants = [f"{gene}${valid_variant}" for valid_variant in valid_variants]
    
    if gene in ["IL6R", "MCL1", "ILF2", "BCL9", "CKS1B"]:
        gene_variants.append("1q21$amplification_(IL6R,_MCL1,_ILF2,_BCL9,_CKS1B)")

    if gene in ["PDGFRA", "KIT"]:
        gene_variants.append("4q12$amplification_(PDGFRA,_KIT)")

    return list(set(gene_variants))
