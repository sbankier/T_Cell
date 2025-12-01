#!/usr/bin/env python3

import pandas as pd
import numpy as np
from tqdm import tqdm
import findr
import yaml
import argparse


def load_data(chr_n, ev_pre, peak_fn, mrna_fn, geno_pre):

	"""import and process input files"""

	#import exposure variable, chromatin, gene expression and ev genotypes
	peak=pd.read_csv(peak_fn, delimiter='\t')
	mrna=pd.read_csv(mrna_fn, delimiter='\t')
	ev=pd.read_csv(ev_pre+chr_n+'.tsv', delimiter='\t')
	geno=pd.read_csv(geno_pre+chr_n+'.tsv', delimiter='\t')

	#process chromatin data
	ncols=list(peak.columns[0:4])+list([s[1:] for s in peak.columns[4:]])
	peak.columns=ncols

	return ev, peak, mrna, geno


def apply_findr(atype, qparms, a_var, ev, geno, peak, mrna, l):

	"""run findr for set causal direction"""

	##select ev genotypes and order chromatin and gene expression
	a_ev=ev.loc[ev['finemapped_cs_coloc'] == a_var]
	a_i=qparms[1].loc[qparms[1][qparms[2]] == a_ev[qparms[0]].values[0]]
	b_i=qparms[3].copy()
	geno_i=geno.loc[geno['variant_id'] == a_ev['variant_id'].values[0]].dropna(axis=1).drop_duplicates('variant_id')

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
		'finemapped_cs_coloc': a_ev['finemapped_cs_coloc'].values[0],
		'exposure_variable': a_ev['variant_id'].values[0],
		qparms[2]: a_ev[qparms[0]].values[0], 
		qparms[4]: b_i[qparms[4]]})

	#obtain dataframe with all tests
	for p in ['p2', 'p3', 'p4', 'p5']:
		findr_df[p]=ans[p][0]

	#calculate mediation test combination
	p2p3=findr_df['p2']*findr_df['p3']
	findr_df['p2p3']=p2p3

	return findr_df


def main():

	"""main executable"""

	#read config
	config_fn='/gpfs/commons/home/sbankier/lappalainen_lab/sbankier/scripts/config/findr_mediation.yml'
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
	ev, peak, mrna, geno = load_data(chr_n, cpaths[dparms[0]], cpaths['peak'], cpaths['mrna'], cpaths[dparms[1]])

	#set paramters for causal direction
	qparms_full={'chromatin': ('peak', peak, 'peak_name', mrna, 'gene_name'), 
				'gene': ('gene', mrna, 'gene_name', peak, 'peak_name')}
	
	#obtain paramters based on atype
	qparms=qparms_full[atype]

	#initialise findr with path to libfindr.so
	l=findr.lib(path=cpaths['findr'],loglv=6,rs=0,nth=0)

	#run findr for all exposure variables
	print('\nRunning Findr...\n')
	res_l=[]
	for a_var in tqdm(ev['finemapped_cs_coloc']):
		res=apply_findr(atype, qparms, a_var, ev, geno, peak, mrna, l)
		res_l.append(res)

	#assemble results as dataframe
	print('\nProcessing Findr output...')
	findr_out=pd.concat(res_l)

	#export results
	out_a={'chromatin': 'mediation/caqtl_CD4T_combined_sig_shared_inpeak_findr_results_chr',
			'gene': 'mediation/eqtl_all_CD4T_cells_gene_expression_chr'}
	findr_out.to_csv(cpaths['out']+out_a[atype]+chr_n+'.tsv', sep='\t', index=None)
	print('\nComplete.\n')


if __name__ == "__main__":
	main()
