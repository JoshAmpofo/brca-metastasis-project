import pandas as pd

#Load Enrichr report
df= pd.read_csv('data/results/pathway_enrichment/Enrichr.human.enrichr.reports.txt',sep='\t')  

#Extract and save top KEGG pathways
kegg_df = df[df['Gene_set'] == 'KEGG_2021_Human'].head(5)
kegg_df.to_csv('data/results/pathway_enrichment/top_kegg_pathways.csv',index=False)

#Extract and save top GO Biological Processes
go_df = df[df['Gene_set'] == 'GO_Biological_Process_2021'].head(10)
go_df.to_csv('data/results/pathway_enrichment/top_go_processes.csv',index=False)

print("Top KEGG and GO results exported successfully to data/results/pathway_enrichment/")


