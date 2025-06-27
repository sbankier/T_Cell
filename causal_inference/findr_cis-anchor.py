#!/usr/bin/env python3

import pandas as pd
import numpy as np
from tqdm import tqdm
import findr
import yaml
import argparse


def load_data(chr_n, cq_fn, peak_fn, exp_fn, geno_fn):

	"""import and process input files"""

	#import instruments, chromatin, gene expression and instrument genotypes
	peak=pd.read_csv(peak_fn, delimiter='\t')
	exp=pd.read_csv(exp_fn, delimiter='\t')
	cq=pd.read_csv(cq_fn+chr_n+'.tsv', delimiter='\t')
	geno=pd.read_csv(geno_fn+chr_n+'.tsv', delimiter='\t')

	#process chromatin data
	ncols=list(peak.columns[0:4])+list([s[1:] for s in peak.columns[4:]])
	peak.columns=ncols

	return cq, peak, exp, geno


def apply_findr(cq_peak, cq, geno, peak, exp, l):

	"""run findr for peak across all genes"""

	#select instrument genotype and remove missing samples
	ins=cq.loc[cq['peak'] == cq_peak]
	geno_i=geno.loc[geno['variant_id'] == ins['caQTL_variant'].values[0]].dropna(axis=1)
	peak_i=peak.loc[peak['peak_name'] == cq_peak]
	exp_i=exp.copy()

	#get common samples
	com=set(geno_i.columns[1:]).intersection(peak_i.columns[4:], exp_i.columns[4:])

	#filter datasets for common samples
	geno_com=geno_i[list(com)].values.astype(np.uint8)
	peak_com=peak_i[list(com)].values.astype(np.float32)
	exp_com=exp_i[list(com)].values.astype(np.float32)

	#run findr
	ans=l.pijs_gassist(geno_com,peak_com,exp_com,na=None,nodiag=False)

	#set dataframe
	findr_df=pd.DataFrame({'peak_name': cq_peak, 'gene_name': exp_i['gene_name']})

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
	cq_fn=config['paths']['cq']
	peak_fn=config['paths']['peak']
	exp_fn=config['paths']['exp']
	geno_fn=config['paths']['geno']
	findr_fn=config['paths']['findr']
	out_fn=config['paths']['out']

	#parse command line argument for chromosome number
	parser=argparse.ArgumentParser()
	parser.add_argument('--chr_n', required=True, type=str, help='Provide chromosome number')
	args=parser.parse_args()
	chr_n=args.chr_n
	print('\nChromosome '+chr_n+'...\n')

	#load processed dataset
	print('Loading datasets...')
	cq, peak, exp, geno = load_data(chr_n, cq_fn, peak_fn, exp_fn, geno_fn)

	#initialise findr with path to libfindr.so
	l=findr.lib(path=findr_fn,loglv=6,rs=0,nth=0)

	#run findr for all instrument caQTLs
	print('\nRunning Findr...\n')
	res_l=[]
	for cq_peak in tqdm(cq['peak']):
		res=apply_findr(cq_peak, cq, geno, peak, exp, l)
		res_l.append(res)

	#assemble results as dataframe
	print('\nProcessing Findr output...')
	findr_out=pd.concat(res_l)

	#export results
	findr_out.to_csv(out_fn+chr_n+'.tsv', sep='\t', index=None)
	print('\nComplete.\n')


if __name__ == "__main__":
	main()





