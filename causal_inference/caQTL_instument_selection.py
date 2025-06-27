#!/usr/bin/env python3

import pandas as pd
from pandas_plink import read_plink1_bin
import yaml
import argparse


def load_data(chr_n, fin_pre, cq_pre, geno_pre):

	"""import and process input files"""

	#import finemapping information
	fin_cols=['finemapped_cs_coloc', 'coloc_status', 'Category', 'gene', 'peak', 'caQTL_variant', 'variant_id.x']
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
	fin_sel=fin.loc[(fin['coloc_status'] == c_stat) & (fin['Category'] == cat) & (fin['caQTL_variant'] == fin['variant_id.x'])]

	#add summary stat to coloc SNPs
	fin_cq=pd.merge(fin_sel, cq_filt, left_on=['peak', 'caQTL_variant'], right_on=['phenotype_id', 'variant_id'], how='inner').drop(['phenotype_id', 'variant_id'], axis=1)
	fin_cq_filt=fin_cq.sort_values('pval_nominal').drop_duplicates('peak')

	#filter on chromosome and assemble as matrix
	geno_chr=geno.where(geno.chrom == chr_n, drop=True)
	geno_chr_mat=geno_chr.transpose('variant', 'sample')
	df_geno=pd.DataFrame(geno_chr_mat.values, index=geno_chr_mat.snp.values, columns=geno_chr_mat.iid.values).reset_index()
	df_geno.rename(columns={'index': 'variant_id'}, inplace=True)

	#filter for instrument
	geno_filt=df_geno.loc[df_geno['variant_id'].isin(fin_cq_filt['caQTL_variant'])]

	return fin_cq_filt, geno_filt


def main():

	"""main executable"""

	#read config
	config_fn='/gpfs/commons/home/sbankier/lappalainen_lab/sbankier/scripts/config/caQTL_instument_selection.yml'
	with open(config_fn, 'r') as config_f:
	        config=yaml.safe_load(config_f)

	#import variables from config
	cat=config['category']
	c_stat=config['coloc_status']

	#import paths from config
	fin_pre=config['paths']['fin_pre']
	cq_pre=config['paths']['cq_pre']
	geno_pre=config['paths']['geno_pre']
	ins_out_pre=config['paths']['ins_out_pre']
	ins_geno_out_pre=config['paths']['ins_geno_out_pre']

	#parse command line argument for chromosome number
	parser=argparse.ArgumentParser()
	parser.add_argument('--chr_n', required=True, type=str, help='Provide chromosome number')
	args=parser.parse_args()
	chr_n=args.chr_n
	print('\nChromosome '+chr_n+'...\n')

	#load input files
	print('Loading datasets...')
	fin, cq_filt, geno = load_data(chr_n, fin_pre, cq_pre, geno_pre)

	#select instuments
	print('\nSelecting instruments...')
	fin_cq_filt, geno_filt = get_instruments(chr_n, c_stat, cat, fin, cq_filt, geno)

	#export results
	fin_cq_filt.to_csv(ins_out_pre+chr_n+'.tsv', sep='\t', index=None)
	geno_filt.to_csv(ins_geno_out_pre+chr_n+'.tsv', sep='\t', index=None)
	print('\nComplete.\n')


if __name__ == "__main__":
	main()
