#!/usr/bin/env python3

import pandas as pd
from pandas_plink import read_plink1_bin
import yaml
import argparse


def load_data(chr_n, fin_pre, cq_pre, geno_pre):

	"""import and process input files"""

	#import finemapping information
	fin_cols=['finemapped_cs_coloc', 'coloc_status', 'cs_type_any_var', 'gene', 'peak', 'caQTL_variant', 'variant_id.x']
	fin=pd.read_csv(fin_pre+chr_n+'.tsv', delimiter='\t', usecols=fin_cols)

	#import caQTL summary statistics
	cq=pd.read_csv(cq_pre+chr_n+'.csv', delimiter='\t')
	cq_filt=cq[['phenotype_id', 'variant_id', 'pval_nominal']]

	#import genotypes
	geno=read_plink1_bin(geno_pre+'.bed', 
	geno_pre+'.bim', 
	geno_pre+'.fam', 
	verbose=False)

	return fin, cq_filt, geno


def get_instruments(chr_n, c_stat, cat, fin, cq_filt, geno):

	"""select instruments and instument genotypes"""

	#filter for colocalised variant where SNP is in peak
	fin_sel=fin.loc[(fin['coloc_status'] == c_stat) & (fin['cs_type_any_var'].isin(cat)) & (fin['caQTL_variant'] == fin['variant_id.x'])]

	#add summary stat to coloc SNPs
	fin_cq=pd.merge(fin_sel, cq_filt, left_on=['peak', 'caQTL_variant'], right_on=['phenotype_id', 'variant_id'], how='inner').drop(['phenotype_id', 'variant_id'], axis=1)
	fin_cq_filt=fin_cq.sort_values('pval_nominal').drop_duplicates('peak')

	#filter for variant and assemble as matrix
	geno_sel=geno[:,geno['snp'].isin(fin_cq_filt['caQTL_variant'])]
	geno_mat=geno_sel.transpose('variant', 'sample').values
	df_geno=pd.DataFrame(geno_mat, index=geno_sel.snp.values, columns=geno_sel.iid.values).reset_index()
	df_geno.rename(columns={'index': 'variant_id'}, inplace=True)

	return fin_cq_filt, df_geno


def main():

	"""main executable"""

	#read config
	config_fn='/gpfs/commons/home/sbankier/lappalainen_lab/sbankier/scripts/config/caQTL_instrument_selection.yml'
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
	fin, cq_filt, geno = load_data(chr_n, cpaths['fin'], cpaths['cq'], cpaths['geno'])

	#select instuments
	print('\nSelecting instruments...')
	fin_cq_filt, geno_filt = get_instruments(chr_n, cparms['coloc_status'], cparms['category'], fin, cq_filt, geno)

	#export results
	fin_cq_filt.to_csv(cpaths['ins_out']+chr_n+'.tsv', sep='\t', index=None)
	geno_filt.to_csv(cpaths['ins_geno_out']+chr_n+'.tsv', sep='\t', index=None)
	print('\nComplete.\n')


if __name__ == "__main__":
	main()
