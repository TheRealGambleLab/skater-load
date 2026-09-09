import pickle
import logging
import pandas as pd

from pathlib import Path

from formats import GeneSimple

from typing import cast

from .bam import LoadingError

def unpack_gene(dataframe:pd.DataFrame,gene:str) -> GeneSimple:
	df = dataframe[dataframe['gene'] == gene]
	if len(df) == 0: raise LoadingError('Invalid gene')

	# Get gene's chromosome
	chrom = df['chromosome'].unique()
	if len(chrom) > 1: raise LoadingError('Invalid chromosome')
	else: chrom = chrom[0]

	# Get gene's strand
	strand = df['strand'].unique()
	if len(strand) > 1: raise LoadingError('Invalid strand')
	else: strand = strand[0]

	# Get genes TSS and upstream neighbor
	upstream = min(df[df['type'] == 'txstart']['start'].unique())
	txstart = df[df['type'] == 'txstart']['stop'].unique()

	# Get gene's TES and downstream neighbor
	txend = df[df['type'] == 'txend']['start'].unique()
	downstream = max(df[df['type'] == 'txend']['stop'].unique())

	# Get introns
	introns = [(row['start'],row['stop']) for i,row in df[df['type'] == 'intron'].iterrows()]

	return GeneSimple(str(gene),chrom,strand,upstream,txstart,introns,txend,downstream)

def unpack_genome(dataframe:pd.DataFrame) -> dict[str,GeneSimple]:
	genome = {}
	for gene,df in dataframe.groupby('gene'):
		# Save information to genome
		try: genome[gene] = unpack_gene(df,cast(str,gene))
		except LoadingError: continue
	return genome

def dumpGenome(df_path:Path,out_path:Path) -> None:
	logger = logging.getLogger('__main__')
	df = pd.read_csv(df_path,sep='\t')
	logger.debug('read dataframe')

	genome = unpack_genome(df)
	logger.debug('unpacked genome')

	out_path.parent.mkdir(parents=True,exist_ok=True)
	with open(out_path,'wb') as file:
		pickle.dump(genome,file)
	logger.debug('done')
