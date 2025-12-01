#!/usr/bin/env python3

import pandas as pd
import numpy as np
import yaml
import argparse


def assemble_res(res_pre, fin_pre):

	"""Import findr results and process"""

	#process findr results per chromosome
	res_l=[]
	fin_l=[]
	for chr_n in range(1,23, 1):

		#import findr results
		print("\n\tProcessing chromosome "+str(chr_n)+'...')
		res=pd.read_csv(res_pre+str(chr_n)+'.tsv', delimiter='\t')
		res=res.loc[res['p2p3'] > 0.5]
		res['chromosome']=chr_n
		res_l.append(res)

		#import finemapping results
		fin=pd.read_csv(fin_pre+str(chr_n)+'.tsv', delimiter='\t')
		fin['chromosome']=chr_n
		fin_l.append(fin)

	#assemble as single dataframe
	res_all=pd.concat(res_l)
	fin_all=pd.concat(fin_l)

	return res_all, fin_all


def fdr_filt(atype, res, thd):

	"""filter Findr results to selected FDR threshold"""

	#loop through steps to get mean FDR
	steps=np.arange(0.5, 1, 0.001)
	fdr_l=[]
	for s in steps:
	    fdr=1-res.loc[res['p2p3'] >= s]['p2p3'].mean()
	    fdr_l.append(fdr)
	fdr_filt=pd.DataFrame({'p2p3': steps, 'FDR': fdr_l})

	#identify closest PP to desired threshold
	sel=fdr_filt.iloc[(fdr_filt['FDR'].dropna()-thd).abs().argsort()[:1]].values[0][0]
	res_fdr=res.loc[res['p2p3'] >= sel].sort_values('p2p3', ascending=False)

	return res_fdr


def annotate_res(atype, res_fdr, tss_fn, dist, fin, out_pre, thd):

	#get triplet information
	fin_filt=fin[['peak', 'variant_id', 'gene', 'finemapped_cs_coloc']]
	fin_filt.columns=['peak_name', 'exposure_variable', 'gene_name', 'finemapped_cs_coloc']
	fin_trp=fin_filt.copy()
	fin_trp['coloc_triplet']=True

	#add triplet information to FDR filtered results
	fdr_trp=pd.merge(res_fdr, fin_trp, on=['peak_name', 'exposure_variable', 'gene_name', 'finemapped_cs_coloc'], how='left')
	fdr_trp['coloc_triplet']=fdr_trp['coloc_triplet'].fillna(0).astype(bool)

	#import tss stats for all B variables
	tss=pd.read_csv(tss_fn, delimiter='\t', usecols=[0, 1, 3])
	tss['#chr']=tss['#chr'].str.replace('chr', '', regex=False).astype('int64')

	if atype == 'chromatin':

		#add gene TSS and get exposure variable position
		res_reg=pd.merge(fdr_trp, tss, on='gene_name', how='left')
		res_reg['variant_position']=res_reg['exposure_variable'].str.extract(r':(\d+)\[')[0].astype(int)

		#identify cis and trans genes based on proximity to exposure variable
		res_reg['gene_ev_proximity'] = (
		    (res_reg['#chr'] == res_reg['chromosome']) & 
		    (res_reg['variant_position'].between(res_reg['start'] - dist, res_reg['start'] + dist))
		).map({True: 'cis', False: 'trans'})

		#update column order
		ncols=['finemapped_cs_coloc', 'exposure_variable', 'chromosome', 'peak_name', 'gene_name', 'coloc_triplet', 'gene_ev_proximity', 'p2', 'p3', 'p4', 'p5', 'p2p3']
		res_prc=res_reg[ncols]

	elif atype == 'gene':

		#add gene TSS and get exposure variable position
		res_reg=pd.merge(fdr_trp, tss, on='peak_name', how='left')
		res_reg['variant_position']=res_reg['exposure_variable'].str.extract(r':(\d+)\[')[0].astype(int)

		#identify cis and trans genes based on proximity to exposure variable
		res_reg['peak_ev_proximity'] = (
		    (res_reg['#chr'] == res_reg['chromosome']) & 
		    (res_reg['variant_position'].between(res_reg['start'] - dist, res_reg['start'] + dist))
		).map({True: 'cis', False: 'trans'})

		#update column order
		ncols=['finemapped_cs_coloc', 'exposure_variable', 'chromosome', 'gene_name', 'peak_name', 'coloc_triplet', 'peak_ev_proximity', 'p2', 'p3', 'p4', 'p5', 'p2p3']
		res_prc=res_reg[ncols]

	else:
		raise ValueError(f"Invalid vtype '{vtype}'. Expected 'chromatin' or 'gene'.")

	#get output path
	out_a={'chromatin': 'caqtl_CD4T_combined_sig_shared_inpeak_findr_results_mediation_',
	'gene': 'eqtl_all_CD4T_cells_gene_expression_mediation_'}
	out_fn=out_pre+out_a[atype]+str(int(thd*100))+'FDR.tsv'
	
	#export filtered results
	res_prc.to_csv(out_fn, sep='\t', index=None)


def main():

	"""main executable"""
	
	#read config
	config_fn='/gpfs/commons/home/sbankier/lappalainen_lab/sbankier/scripts/config/mediation_results_filter.yml'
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
		raise ValueError(f"Unsupported A-variable: {atype}. Expected 'gene' or 'chromatin'")

	#set correct paths for atype
	dparms_full={'chromatin': ['cres_pre', 'cfin_pre', 'mrna_fn'], 'gene': ['eres_pre', 'efin_pre', 'peak_fn']}
	dparms=dparms_full[atype]

	#load and assemble findr output
	print('\nLoading results...')
	res, fin =assemble_res(cpaths[dparms[0]], cpaths[dparms[1]])

	#filter results for all threshold and test combinations from config
	print('\nFiltering results...')
	fdr_dict={}
	for parms in cparms['test_parms']:
		print(f"\n\t{int(parms['thd'] * 100)}% FDR...")
		res_fdr=fdr_filt(atype, res, parms['thd'])
		fdr_dict[parms['thd']]=res_fdr

	#annotate output
	print('\nAnnotating results...')
	for parms in cparms['test_parms']:
		annotate_res(atype, fdr_dict[parms['thd']], cpaths[dparms[2]], cparms['dist_parms']['dist'], fin, cpaths['out_pre'], parms['thd'])
	print('\nComplete.\n')


if __name__ == "__main__":
	main()