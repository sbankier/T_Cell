import pandas as pd

#assemble all findr results as single dataframe
df_l=[]
for chr_n in range(1,23, 1):
	df=pd.read_csv('results/findr_output/caqtl_CD4T_combined_sig_shared_inpeak_findr_results_chr'+str(x)+'.tsv', delimiter='\t')
	df['chromosome']=chr_n
	df_l.append(df)

res=pd.concat(df_l)


