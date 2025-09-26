#!/usr/bin/env python3

import pandas as pd
import numpy as np
from tqdm import tqdm
import findr
import yaml
import argparse


def load_data(chr_n, ins_pre, peak_fn, exp_fn, geno_pre):

	"""import and process input files"""

	#import instruments, chromatin, gene expression and instrument genotypes
	peak=pd.read_csv(peak_fn, delimiter='\t')
	exp=pd.read_csv(exp_fn, delimiter='\t')
	ins=pd.read_csv(ins_pre+chr_n+'.tsv', delimiter='\t')
	geno=pd.read_csv(geno_pre+chr_n+'.tsv', delimiter='\t')

	#process chromatin data
	ncols=list(peak.columns[0:4])+list([s[1:] for s in peak.columns[4:]])
	peak.columns=ncols

	return ins, peak, exp, geno


def apply_findr(atype, qparms, qtl_a, ins, geno, peak, exp, l):

	"""run findr for set causal direction"""

	##select instrument genotypes and order chromatin and gene expression
	a_ins=ins.loc[ins[qparms[0]] == qtl_a]
	a_i=qparms[1].loc[qparms[1][qparms[2]] == qtl_a]
	b_i=qparms[3].copy()
	geno_i=geno.loc[geno['variant_id'] == a_ins[qparms[5]].values[0]].dropna(axis=1).drop_duplicates('variant_id')

	#get common samples
	com=set(geno_i.columns[1:]).intersection(a_i.columns[4:], b_i.columns[4:])

	#filter datasets for common samples
	geno_com=geno_i[list(com)].values.astype(np.uint8)
	a_com=a_i[list(com)].values.astype(np.float32)
	b_com=b_i[list(com)].values.astype(np.float32)

	#run findr
	ans=l.pijs_gassist(geno_com,a_com,b_com,na=None,nodiag=False)

	#set dataframe
	findr_df=pd.DataFrame({
		'instrument': a_ins[qparms[5]].values[0],
		qparms[2]: qtl_a, 
		qparms[4]: b_i[qparms[4]]})

	#obtain dataframe with all tests
	for p in ['p2', 'p3', 'p4', 'p5']:
		findr_df[p]=ans[p][0]

	#calculate test combinations
	p2p3=findr_df['p2']*findr_df['p3']
	p2p5=findr_df['p2']*findr_df['p5']
	findr_df['p2p3']=p2p3
	findr_df['p2p5']=p2p5

	return findr_df


def main():

	"""main executable"""

	#read config
	config_fn='/gpfs/commons/home/sbankier/lappalainen_lab/sbankier/scripts/config/findr_cis-anchor.yml'
	with open(config_fn, 'r') as config_f:
			config=yaml.safe_load(config_f)

	#import paths from config
	cpaths=config['paths']

	#parse command line argument for chromosome number and atype
	parser=argparse.ArgumentParser()
	parser.add_argument('--chr_n', required=True, type=str, help='Provide chromosome number')
	parser.add_argument('--atype', required=True, type=str, help='Set atype')
	args=parser.parse_args()
	chr_n=args.chr_n
	atype=args.atype
	print('\nA-variable: '+atype+'...')
	print('\nChromosome '+chr_n+'...\n')

	#check for valid atype
	if atype not in ('gene', 'chromatin'):
		raise ValueError(f"Unsupported A-variable: {atype}. Please use 'gene' or 'chromatin'")

	#set correct paths for atype
	dparms_full={'chromatin': ['cq', 'cgeno'], 'gene': ['eq', 'egeno']}
	dparms=dparms_full[atype]

	#load processed dataset
	print('Loading datasets...')
	ins, peak, exp, geno = load_data(chr_n, cpaths[dparms[0]], cpaths['peak'], cpaths['exp'], cpaths[dparms[1]])

	#set paramters for causal direction
	qparms_full={'chromatin': ('peak', peak, 'peak_name', exp, 'gene_name', 'caQTL_variant'), 
				'gene': ('phenotype_id', exp, 'gene_name', peak, 'peak_name', 'variant_id')}
	
	#obtain paramters based on atype
	qparms=qparms_full[atype]

	#initialise findr with path to libfindr.so
	l=findr.lib(path=cpaths['findr'],loglv=6,rs=0,nth=0)

	#run findr for all instrument caQTLs
	print('\nRunning Findr...\n')
	res_l=[]
	for qtl_a in tqdm(ins[qparms[0]]):
		res=apply_findr(atype, qparms, qtl_a, ins, geno, peak, exp, l)
		res_l.append(res)

	#assemble results as dataframe
	print('\nProcessing Findr output...')
	findr_out=pd.concat(res_l)

	#export results
	out_a={'chromatin': 'forward/caqtl_CD4T_combined_sig_shared_inpeak_findr_results_chr',
			'gene': 'reverse/eqtl_all_CD4T_cells_gene_expression_chr'}
	findr_out.to_csv(cpaths['out']+out_a[atype]+chr_n+'.tsv', sep='\t', index=None)
	print('\nComplete.\n')


if __name__ == "__main__":
	main()





