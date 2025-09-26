#!/usr/bin/env python3

import pandas as pd
import numpy as np
import yaml
import argparse


def process_res(atype, res_pre, tss_fn, dist, fin_pre=None):

	"""Import findr results and process"""

	#finemapping required from chromatin
	if atype == "chromatin" and fin_pre is None:
		raise ValueError("fin_pre must be provided when atype='chromatin'")

	#import tss stats for all B variables
	tss=pd.read_csv(tss_fn, delimiter='\t', usecols=[0, 1, 3])

	#process findr results per chromosome
	res_l=[]
	for chr_n in range(1,23, 1):

		#import findr results
		print("\nProcessing chromosome "+str(chr_n)+'...')
		res=pd.read_csv(res_pre+str(chr_n)+'.tsv', delimiter='\t')
		res['chromosome']=chr_n

		#Use finemapping results if atype is chromatin
		if atype == 'chromatin':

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
			res_reg=pd.merge(res_coloc, tss, on='gene_name', how='left')
			res_reg['variant_position']=res_reg['instrument'].str.extract(r':(\d+)\[')[0].astype(int)

			#identify cis and trans genes based on proximity to instrument
			res_reg['gene_instrument_proximity'] = (
			    (res_reg['#chr'] == 'chr'+str(chr_n)) & 
			    (res_reg['variant_position'].between(res_reg['start'] - dist, res_reg['start'] + dist))
			).map({True: 'cis', False: 'trans'})

			#update column order
			ncols=['instrument', 'chromosome', 'caQTL_finemapped_cs', 'peak_name', 'gene_name', 'coloc_status', 'gene_instrument_proximity', 'p2', 'p3', 'p4', 'p5', 'p2p3', 'p2p5']
			res_prc=res_reg[ncols]

		elif atype == 'gene':

			#add gene TSS and get instrument position
			res_reg=pd.merge(res, tss, on='peak_name', how='left')
			res_reg['variant_position']=res_reg['instrument'].str.extract(r':(\d+)\[')[0].astype(int)

			#identify cis and trans genes based on proximity to instrument
			res_reg['peak_instrument_proximity'] = (
			    (res_reg['#chr'] == 'chr'+str(chr_n)) & 
			    (res_reg['variant_position'].between(res_reg['start'] - dist, res_reg['start'] + dist))
			).map({True: 'cis', False: 'trans'})

			#update column order
			ncols=['instrument', 'chromosome', 'gene_name', 'peak_name', 'peak_instrument_proximity', 'p2', 'p3', 'p4', 'p5', 'p2p3', 'p2p5']
			res_prc=res_reg[ncols]

		#append to list
		res_l.append(res_prc)

	#assemble as single dataframe
	res_all=pd.concat(res_l)

	return res_all


def fdr_filt(atype, res, thd, test, out_pre):

	"""filter Findr results to selected FDR threshold"""

	#loop through steps to get mean FDR
	steps=np.arange(0.5, 1, 0.001)
	fdr_l=[]
	for s in steps:
	    fdr=1-res.loc[res[test] >= s][test].mean()
	    fdr_l.append(fdr)
	fdr_filt=pd.DataFrame({test: steps, 'FDR': fdr_l})

	#identify closest PP to desired threshold
	sel=fdr_filt.iloc[(fdr_filt['FDR'].dropna()-thd).abs().argsort()[:1]].values[0][0]
	net_fdr=res.loc[res[test] >= sel].sort_values(test, ascending=False)

	#get output path
	out_a={'chromatin': 'forward/filtered/caqtl_CD4T_combined_sig_shared_inpeak_findr_results_',
	'gene': 'reverse/filtered/eqtl_all_CD4T_cells_gene_expression_findr_results_'}
	if test == 'p2p5':
		out_fn=out_pre+out_a[atype]+'IV_'+str(int(thd*100))+'FDR.tsv'
	elif test == 'p2p3':
		out_fn=out_pre+out_a[atype]+'mediation_'+str(int(thd*100))+'FDR.tsv'
	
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

	#parse command line argument for atype
	parser=argparse.ArgumentParser()
	parser.add_argument('--atype', required=True, type=str, help='Set atype')
	args=parser.parse_args()
	atype=args.atype
	print('\nA-variable: '+atype+'...')

	#check for valid atype
	if atype not in ('gene', 'chromatin'):
		raise ValueError(f"Unsupported A-variable: {atype}. Please use 'gene' or 'chromatin'")

	#set correct paths for atype
	dparms_full={'chromatin': ['cres_pre', 'exp_fn'], 'gene': ['eres_pre', 'peak_fn']}
	dparms=dparms_full[atype]

	#process findr results
	print('\nLoading results...')
	res=process_res(atype, cpaths[dparms[0]], cpaths[dparms[1]], cparms['dist_parms']['dist'], cpaths['fin_pre'])

	#filter results for all threshold and test combinations from config
	print('\nFiltering results...')
	for parms in cparms['test_parms']:
		fdr_filt(atype, res, parms['thd'], parms['test'], cpaths['out_pre'])
	print('\nComplete.\n')

if __name__ == "__main__":
	main()