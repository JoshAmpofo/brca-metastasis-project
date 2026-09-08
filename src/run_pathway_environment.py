import json
import gseapy as gp

#1. Load selecte features from JSON file
 with open('data/processed/selected_features.json','r') as f:
	selected_features = json.load(f)

# If JSON is a list of feature names:
if isinstance(selected_features,dict):
	#Extract keys or values depending on structure
	feature_list=list(selected_features.keys())
else:
	feature_list= selected_features

#2. Clean prefixes ('expr_', 'cnv_', 'prot_') to get clean gene symbols
gene_symbols = list(set([
	feat.replace('expr_',"").replace('cnv_',"").replace 'prot_',"")
	for feat in feature_list
]))

	print(f"Successfully extracted {len(gene_symbols)} unique gene symbols.")

#3. Run pathway enrinchment via Enrinchr
enr=gp.enrichr(
	gene_list=gene_symbols
	gene_sets=['KEGG_2021_Human','GO_Biological_Process_2021']
	organism='human'
	outdir='data/results/pathway_enrichment'
)

print("Pathway enrichment complete! Results saved to data/results/pathway_enrichment")
