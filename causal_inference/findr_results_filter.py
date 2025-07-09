#!/usr/bin/env python3

import pandas as pd
import numpy as np
import yaml


def process_res(res_pre, fin_pre, exp_fn, dist):

	"""Import findr results and process using finemapping data"""

	#import tss stats for all genes
	tss=pd.read_csv(exp_fn, delimiter='\t', usecols=[0, 1, 3])

	#process findr results per chromosome
	res_l=[]
	for chr_n in range(1,23, 1):

		#import findr results
		print("\nProcessing chromosome "+str(chr_n)+'...')
		res=pd.read_csv(res_pre+str(chr_n)+'.tsv', delimiter='\t')
		res['chromosome']=chr_n

		#import fine mapping results
		fine_cols=['peak', 'caQTL_variant', 'finemapped_cs', 'gene', 'coloc_status']
		fine=pd.read_csv(fin_pre+str(chr_n)+'.tsv', delimiter='\t', usecols=fine_cols).drop_duplicates()
		fine.columns=['peak_name', 'caQTL_finemapped_cs', 'instrument', 'gene_name', 'coloc_status']

		#add credible set information to results for all instruments
		cs=fine[['instrument', 'peak_name', 'caQTL_finemapped_cs']].drop_duplicates()
		res_cs=pd.merge(res, cs, on=['instrument', 'peak_name'], how='inner')

		#filter finemapping results for chromatin peaks with instruments
		res_filt=res[['instrument', 'peak_name']].drop_duplicates()
		res_fine=pd.merge(fine, res_filt, on=['instrument', 'peak_name'], how='inner')
		res_fine_filt=res_fine[['peak_name', 'caQTL_finemapped_cs', 'coloc_status']].drop_duplicates()

		#get all genes that colocalise with instrument on a cs level
		coloc_filt=fine.drop('instrument', axis=1).drop_duplicates()
		coloc_genes=pd.merge(coloc_filt, res_fine_filt, on=['peak_name', 'caQTL_finemapped_cs', 'coloc_status'], how='inner')

		#add coloc status to findr results on cs level
		res_coloc=pd.merge(res_cs, coloc_genes, on=['peak_name', 'caQTL_finemapped_cs', 'gene_name'], how='left')
		res_coloc['coloc_status']=res_coloc['coloc_status'].fillna('False')

		#add gene TSS and get instrument position
		res_reg=pd.merge(res_coloc_cs, tss, on='gene_name', how='left')
		res_reg['variant_position']=res_reg['instrument'].str.extract(r':(\d+)\[')[0].astype(int)

		#identify cis and trans genes based on proximity to instrument
		res_reg['gene_instrument_proximity'] = (
		    (res_reg['#chr'] == 'chr'+str(chr_n)) & 
		    (res_reg['variant_position'].between(res_reg['start'] - dist, res_reg['start'] + dist))
		).map({True: 'cis', False: 'trans'})

		#update column order
		ncols=['instrument', 'chromosome', 'caQTL_finemapped_cs', 'peak_name', 'gene_name', 'coloc_status', 'gene_instrument_proximity', 'p2', 'p3', 'p4', 'p5', 'p2p3', 'p2p5']
		res_coloc_cs_dist=res_reg[ncols]

		#append to list
		res_l.append(res_coloc_cs_dist)

	#assemble as single dataframe
	res_all=pd.concat(res_l)

	return res_all


def fdr_filt(res, thd, test, out_pre):

	"""filter Findr results to selected FDR threshold"""

	#loop through steps to get mean FDR
	steps=np.arange(0.5, 1, 0.01)
	fdr_l=[]
	for s in steps:
	    fdr=1-res.loc[res[test] >= s][test].mean()
	    fdr_l.append(fdr)
	fdr_filt=pd.DataFrame({test: steps, 'FDR': fdr_l})
	
	#identify closest PP to desired threshold
	sel=fdr_filt.iloc[(fdr_filt['FDR']-thd).abs().argsort()[:1]].values[0][0]
	selr=np.round(sel, 2)
	net_fdr=res.loc[res[test] >= selr].sort_values(test, ascending=False)

	#get output path
	if test == 'p2p5':
		out_fn=out_pre+'IV_'+str(int(thd*100))+'FDR.tsv'
	elif test == 'p2p3':
		out_fn=out_pre+'mediation_'+str(int(thd*100))+'FDR.tsv'
	
	#export filtered results
	net_fdr.to_csv(out_fn, sep='\t', index=None)


def main():

	"""main executable"""
	
	#read config
	config_fn='/gpfs/commons/home/sbankier/lappalainen_lab/sbankier/scripts/config/findr_results_filter.yml'
	with open(config_fn, 'r') as config_f:
	        config=yaml.safe_load(config_f)

	#import paramters and paths from config
	cpaths=config['paths']
	cparms=config['parms']

	#proces findr results
	print('\nLoading results...')
	res=process_res(cpaths['res_pre'], cpaths['fin_pre'], cpaths['exp_fn'], cparms['dist_parms']['dist'])

	#filter results for all threshold and test combinations from config
	print('\nFiltering results...')
	for parms in cparms['test_parms']:
		fdr_filt(res, parms['thd'], parms['test'], cpaths['out_pre'])
	print('\nComplete.\n')

if __name__ == "__main__":
	main()