#!/usr/bin/env python3

import pandas as pd
from pandas_plink import read_plink1_bin
import yaml
import argparse


def load_data(chr_n, eq_pre, geno_pre):

	"""import and process input files"""

	#import caQTL summary statistics
	eq=pd.read_csv(eq_pre+chr_n+'.csv', delimiter='\t')
	eq_filt=eq[['phenotype_id', 'variant_id', 'pval_nominal']]

	#import genotypes
	geno=read_plink1_bin(geno_pre+'.bed', 
	geno_pre+'.bim', 
	geno_pre+'.fam', 
	verbose=False)

	return eq_filt, geno


def get_instruments(chr_n, pv_thd, eq_filt, geno):

	"""select instruments and instument genotypes"""

	#filter for lead variant per gene
	eq_sig=eq_filt.loc[eq_filt['pval_nominal'] <= pv_thd]
	eq_ins=eq_sig.sort_values('pval_nominal').drop_duplicates('phenotype_id')

	#filter for variant and assemble as matrix
	geno_sel=geno[:,geno['snp'].isin(eq_ins['variant_id'])]
	geno_mat=geno_sel.transpose('variant', 'sample').values
	df_geno=pd.DataFrame(geno_mat, index=geno_sel.snp.values, columns=geno_sel.iid.values).reset_index()
	df_geno.rename(columns={'index': 'variant_id'}, inplace=True)

	return eq_ins, df_geno


def main():

	"""main executable"""

	#read config
	config_fn='/gpfs/commons/home/sbankier/lappalainen_lab/sbankier/scripts/config/eQTL_instrument_selection.yml'
	with open(config_fn, 'r') as config_f:
	        config=yaml.safe_load(config_f)

	#import paths and variables from config
	cpaths=config['paths']
	cparms=config['parms']

	#parse command line argument for chromosome number
	parser=argparse.ArgumentParser()
	parser.add_argument('--chr_n', required=True, type=str, help='Provide chromosome number')
	args=parser.parse_args()
	chr_n=args.chr_n
	print('\nChromosome '+chr_n+'...\n')

	#load input files
	print('Loading datasets...')
	eq_filt, geno = load_data(chr_n, cpaths['eq'], cpaths['geno'])

	#select instuments
	print('\nSelecting instruments...')
	eq_ins, geno_filt = get_instruments(chr_n, float(cparms['pv_thd']), eq_filt, geno)

	#export results
	eq_ins.to_csv(cpaths['ins_out']+chr_n+'.tsv', sep='\t', index=None)
	geno_filt.to_csv(cpaths['ins_geno_out']+chr_n+'.tsv', sep='\t', index=None)
	print('\nComplete.\n')
	

if __name__ == "__main__":
	main()
