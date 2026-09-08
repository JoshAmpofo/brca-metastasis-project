import json
import gseapy as gp

#1. Load selected features from JSON file
with open('data/processed/selected_features.json','r') as f:
	selected_features = json.load(f)

#Extract features regadless of  whether stored as list or dictionary
feature_list = [] 
if isinstance(selected_features,dict):
	for k, v in selected_features.items():
		if isinstance(v,list):
			feature_list.extend(v)
		else:
			feature_list.append(k)
else:
	feature_list = selected_features

#2. Clean prefixes ('expr_', cnv_', 'prot_') to get clean gene symbols 
gene_symbols = list(set([
	str(feat).replace('expr_',"").replace('cnv_',"").replace('prot_',"")
	for feat in feature_list
]))
 

print(f"Successfully extracted {len(gene_symbols)} unique gene symbols.")

#3. Run pathway enrichment via Enrichr
enr= gp.enrichr(
	gene_list= gene_symbols,
	gene_sets= ['KEGG_2021_Human','GO_Biological_Process_2021'],
	organism ='human',
	outdir='data/results/pathway_enrichment',
	cutoff=1.0
)

print("Pathway enrichment complete! Results saved to data/results/pathway_enrichment.")
