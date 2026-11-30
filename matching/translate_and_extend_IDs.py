import pandas as pd
import pickle
import os 
import networkx as nx 
import argparse

class MappingObject:
    def __init__(self):
        self._oncotree, self._oncotree_mappings, self._cosmic_classification_df, self._nci_mapping, self._cosmic_id_set = self.load_data()

    # Private function to load the data

    def load_data(self):
        script_dir = os.path.dirname(os.path.realpath(__file__))
        
        cosmic_classification_path = os.path.join(script_dir, "/home/ukt.ad.local/kimastd1/Daten/Cosmic_Classification_v100_GRCh38.tsv")
        cosmic_classification_df = pd.read_csv(cosmic_classification_path, sep="\t")

        ontology_mappings_path = os.path.join(script_dir, "/home/ukt.ad.local/kimastd1/Daten/ontology_mappings.txt")
        ontology_mappings = pd.read_csv(ontology_mappings_path, sep="\t", index_col=0)
        nci_mapping = ontology_mappings["NCIT_CODE"].dropna().str.replace(",", ";").str.replace(" ", "").str.split(";").to_dict()

        cosmic_id_set = set(cosmic_classification_df["NCI_CODE"].dropna())

        oncotree_path = os.path.join(script_dir, "/home/ukt.ad.local/kimastd1/Daten/oncotree_tree.pkl")
        with open(oncotree_path, "rb") as f:
            oncotree = pickle.load(f)

        oncotree_mappings_path = os.path.join(script_dir, "/home/ukt.ad.local/kimastd1/Daten/oncotree_mappings.pkl")
        with open(oncotree_mappings_path, "rb") as f:
            oncotree_mappings = pickle.load(f)

        return oncotree, oncotree_mappings, cosmic_classification_df, nci_mapping, cosmic_id_set


    # Private function to get related ONCOTREE terms
    def _get_related_ONCOTREE_terms(self, oncotree_id):
        if pd.isna(oncotree_id):
            return oncotree_id
        
        splits = oncotree_id.split(";")
        ids = [id.strip() for id in splits]

        unique_related_diseases = set()

        for id in ids:
            # Get the ancestors for the current oncotree_id
            ancestors = nx.ancestors(self._oncotree, id)

            # Extract ancestor names and main types using the oncotree_mappings
            ancestor_names = [self._oncotree_mappings.get(ancestor).get("name") for ancestor in ancestors]
            ancestor_main_types = [self._oncotree_mappings.get(ancestor).get("main") for ancestor in ancestors]

            related_diseases = ancestor_names + ancestor_main_types

            # Clean up the related diseases list by removing invalid entries
            cleaned_diseases = [
                disease for disease in related_diseases
                if disease not in [None, ''] and not (isinstance(disease, float) and math.isnan(disease))
            ]
            cleaned_diseases += [id]
            cleaned_diseases += [self._oncotree_mappings.get(id).get("name")]
            cleaned_diseases += [self._oncotree_mappings.get(id).get("main")]

            # Add the cleaned diseases to the unique set
            unique_related_diseases = unique_related_diseases.union(set(cleaned_diseases))

        return ";".join(list(unique_related_diseases))

    # Private function to add solid and liquid tumors
    def _add_solid_liquid_tumors(self, oncotree_id):
        if pd.isna(oncotree_id):
            return oncotree_id
        
        splits = oncotree_id.split(";")
        ids = [id.strip() for id in splits]

        # Check if any cancer type in the list corresponds to liquid or solid tumors
        if any(cancer in ids for cancer in ["Blood Cancer", "Lymphatic Cancer"]):
            splits.append("All Liquid Tumors")
        else:
            splits.append("All Solid Tumors")
        
        return ";".join(splits)


    # Private function to translate ONCOTREE to NCI
    def _translate_ONCOTREE_to_NCI(self, oncotree_id):
        if pd.isna(oncotree_id):
            return oncotree_id
        
        splits = oncotree_id.split(";")
        ids = [id.strip() for id in splits]

        unique_NCI_ids = set()
        for id in ids:
            nci_ids = []
            if id in self._nci_mapping:
                ncis = self._nci_mapping.get(id)
                # Ensure all NCI IDs exist in the cosmic_id_set
                if all(nci_id in self._cosmic_id_set for nci_id in ncis):
                    nci_ids.extend(ncis)
                else:
                    return None
            else:
                return None
            unique_NCI_ids = unique_NCI_ids.union(set(nci_ids))
        
        return ";".join(list(unique_NCI_ids))

    # Private function to process NCI ID
    def _process_NCI_ID(self, nci_id, NCI=False):
        if pd.isna(nci_id):
            return nci_id, nci_id

        ids = set(nci_id.split(";"))

        # Get all entries with exact match
        nci_matches = self._cosmic_classification_df[self._cosmic_classification_df["NCI_CODE"].isin(ids)]
        
        if len(nci_matches) == 0:
            return None, None

        # These are the cosmic phenotype IDs, whose corresponding NCI ID directly matches the input ID
        exact_phenotype_matches = set(nci_matches.dropna(subset="COSMIC_PHENOTYPE_ID")["COSMIC_PHENOTYPE_ID"])
        if len(exact_phenotype_matches) == 0:
            exact_phenotype_matches = None
        else:
            exact_phenotype_matches = ";".join(exact_phenotype_matches)

        related_diseases = set()

        # Apply the get_NCI_ID_of_related_disease function to find related diseases
        related_diseases = related_diseases.union(*nci_matches.apply(lambda x: self._get_NCI_ID_of_related_disease(x), axis=1))
        
        # If not NCI, find phenotype-related diseases
        if not NCI:
            related_diseases = self._get_phenotype_ID_of_related_disease(related_diseases)
  
       
        if len(related_diseases) == 0:
            related_diseases = None
        else:
            related_diseases = ";".join(related_diseases)

        return exact_phenotype_matches, related_diseases
    

    # Public function to get related IDs
    def get_related_IDs(self, oncotree_id):
        # Get the related ONCOTREE terms
        oncotree_related = self._get_related_ONCOTREE_terms(oncotree_id)
        oncotree_related = self._add_solid_liquid_tumors(oncotree_related)
        
        # Translate ONCOTREE ID to NCI ID
        nci = self._translate_ONCOTREE_to_NCI(oncotree_id)
        
        # Process NCI ID related data
        _, nci_related = self._process_NCI_ID(nci, NCI=True)
        
        # Process COSMIC data
        cosmic, cosmic_related = self._process_NCI_ID(nci)
        onco_name = self._map_values(oncotree_id, "name")
        onco_main = self._map_values(oncotree_id, "main")

        # Return all related IDs or any further processing you need
        return oncotree_related, nci_related, cosmic, cosmic_related, onco_name, onco_main
    
    def get_related_oncotree_IDs(self, oncotree_id):
        oncotree_related = self._get_related_ONCOTREE_terms(oncotree_id)
        oncotree_related = self._add_solid_liquid_tumors(oncotree_related)
        return oncotree_related 

    # Private function to get phenotype ID of related diseases
    def _get_phenotype_ID_of_related_disease(self, nci_codes):
        
        # Get rows from cosmic_classification_df where NCI_CODE matches any in the nci_codes set

        inexact_match = self._cosmic_classification_df[
            self._cosmic_classification_df["NCI_CODE"].isin(nci_codes)
        ]

        # Return the COSMIC_PHENOTYPE_ID values after filtering out None or NaN entries
        return set(filter(None, inexact_match["COSMIC_PHENOTYPE_ID"]))

    # Private function to get NCI ID of related diseases
    def _get_NCI_ID_of_related_disease(self, row):
        cols = ["PRIMARY_SITE", "SITE_SUBTYPE_1", "SITE_SUBTYPE_2", "SITE_SUBTYPE_3", 
                "PRIMARY_HISTOLOGY", "HISTOLOGY_SUBTYPE_1", "HISTOLOGY_SUBTYPE_2", "HISTOLOGY_SUBTYPE_3"]

        # Find rows where the columns match the row or contain "NS"
        inexact_match = self._cosmic_classification_df[
            ((self._cosmic_classification_df[cols] == row[cols]) |
             (self._cosmic_classification_df[cols] == "NS")).all(axis=1)
        ]
        
        # Drop rows where NCI_CODE is NaN
        inexact_match = inexact_match.dropna(subset="NCI_CODE")

        # Return the set of NCI_CODE values after filtering out None or NaN entries
        return set(filter(None, inexact_match["NCI_CODE"]))

    def _map_values(self, entry, key):
            if pd.isna(entry):
                return entry
            keys = entry.split(';')
            # Combine the values for all keys
            return ';'.join(self._oncotree_mappings[k][key] for k in keys)

# Usage
def translate_oncotree(oncotree_id):
    mapping_obj = MappingObject()
    return mapping_obj.get_related_IDs(oncotree_id)

def get_related_oncotree(oncotree_id):
    mapping_obj = MappingObject()
    return mapping_obj.get_related_oncotree_IDs(oncotree_id)

def parse_arguments():
    parser = argparse.ArgumentParser(description="Translate or extend Oncotree/COSMIC ID.")

    parser.add_argument("-o", "--oncotree", required=False, help="Oncotree ID to process")
    parser.add_argument("-c", "--cosmic", required=False, help="COSMIC ID to process")

    args = parser.parse_args()

    if not args.oncotree and not args.cosmic:
        parser.error("At least one ID is required: --oncotree or --cosmic")

    return args

def main():
    args = parse_arguments()

    if args.cosmic:
        mapping_obj = MappingObject()
        exact, related = mapping_obj._process_NCI_ID(args.cosmic)
        print("exact")
        print(exact)
        print("related")
        print(related)
    else:
        related = get_related_oncotree(args.oncotree)
        print("related")
        print(related)

if __name__ == "__main__":
    main()

#python translate_and_extend_IDs.py -o COADREAD