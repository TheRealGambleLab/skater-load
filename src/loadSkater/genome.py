import pickle
import logging
import pandas as pd

from pathlib import Path

from formats import GeneSimple

def unpack_genome(dataframe:pd.DataFrame) -> dict[str,GeneSimple]:
	genome = {}
	for gene,df in dataframe.groupby('gene'):
		# Get gene's chromosome
		chrom = df['chromosome'].unique()
		if len(chrom) > 1: continue
		else: chrom = chrom[0]
		
		# Get gene's strand
		strand = df['strand'].unique()
		if len(strand) > 1: continue
		else: strand = strand[0]
		
		# Get genes TSS and upstream neighbor
		upstream = min(df[df['type'] == 'txstart']['start'].unique())
		txstart = df[df['type'] == 'txstart']['stop'].unique()
		
		# Get gene's TES and downstream neighbor
		txend = df[df['type'] == 'txend']['start'].unique()
		downstream = max(df[df['type'] == 'txend']['stop'].unique())
		
		# Get introns
		introns = [(row['start'],row['stop']) for i,row in df[df['type'] == 'intron'].iterrows()]
		
		# Save information to genome
		genome[gene] = GeneSimple(str(gene),chrom,strand,upstream,txstart,introns,txend,downstream)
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
	