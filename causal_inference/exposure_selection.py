#!/usr/bin/env python3

import pandas as pd
from pandas_plink import read_plink1_bin
import yaml
import argparse

def load_data(fin_pre, chr_n, geno_pre):

	"""import and process input files"""

	#import finemapping information
	fin_cols=['coloc_status', 'peak', 'variant_id.x', 'pip.x', 'gene', 'variant_id.y', 'pip.y', 'finemapped_cs_coloc']
	fin=pd.read_csv(fin_pre+chr_n+'.tsv', delimiter='\t', usecols=fin_cols)

	#import genotypes
	geno=read_plink1_bin(geno_pre+'.bed', 
	geno_pre+'.bim', 
	geno_pre+'.fam', 
	verbose=False)

	return fin, geno

def get_exposures(fin, geno, c_stat, vtype):

	"""select exposure variants and exposure genotypes"""

	#filter for colocalised variants
	fin_sel=fin.loc[fin['coloc_status'] == c_stat]

	#get lead variant per vtype
	if vtype == 'caQTL':
		fin_qt=fin_sel[['peak', 'variant_id.x', 'pip.x', 'gene', 'finemapped_cs_coloc']]
		fin_qt=fin_qt.sort_values('pip.x', ascending=False).drop_duplicates(['finemapped_cs_coloc'])
		fin_qt.columns=['peak', 'variant_id', 'pip', 'gene', 'finemapped_cs_coloc']

	elif vtype == 'eQTL':
		fin_qt=fin_sel[['gene', 'variant_id.y', 'pip.y', 'peak', 'finemapped_cs_coloc']]
		fin_qt=fin_qt.sort_values('pip.y', ascending=False).drop_duplicates(['finemapped_cs_coloc'])
		fin_qt.columns=['gene', 'variant_id', 'pip', 'peak', 'finemapped_cs_coloc']

	else:
		raise ValueError(f"Invalid vtype '{vtype}'. Expected 'caQTL' or 'eQTL'.")

	#filter for variant and assemble as matrix
	snp_un=fin_qt[['variant_id']].drop_duplicates()
	geno_sel=geno[:,geno['snp'].isin(fin_qt['variant_id'])]
	geno_mat=geno_sel.transpose('variant', 'sample').values
	df_geno=pd.DataFrame(geno_mat, index=geno_sel.snp.values, columns=geno_sel.iid.values).reset_index()
	df_geno.rename(columns={'index': 'variant_id'}, inplace=True)

	return fin_qt, df_geno

def main():

	"""main executable"""

	#read config
	config_fn='/gpfs/commons/home/sbankier/lappalainen_lab/sbankier/scripts/config/exposure_selection.yml'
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
	print('\nChromosome '+chr_n+'...')

	#load input files
	print('\nLoading datasets...')
	fin, geno = load_data(cpaths['fin'], chr_n, cpaths['geno'])

	#select exposures for forward and reverse causation
	print('\nSelecting forward exposures...')
	cq, cq_geno = get_exposures(fin, geno, cparms['coloc_status'], 'caQTL')
	print('\nSelecting reverse exposures...')
	eq, eq_geno = get_exposures(fin, geno, cparms['coloc_status'], 'eQTL')

	#export results
	print('\nExporting results...')
	cq.to_csv(cpaths['cq_out']+chr_n+'.tsv', sep='\t', index=None)
	cq_geno.to_csv(cpaths['cq_geno_out']+chr_n+'.tsv', sep='\t', index=None)
	eq.to_csv(cpaths['eq_out']+chr_n+'.tsv', sep='\t', index=None)
	eq_geno.to_csv(cpaths['eq_geno_out']+chr_n+'.tsv', sep='\t', index=None)
	print('\nComplete.')
	

if __name__ == "__main__":
	main()