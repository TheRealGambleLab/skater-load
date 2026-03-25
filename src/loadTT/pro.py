import pysam
import pyBigWig
import numpy as np
import pandas as pd

from typing import cast
from pathlib import Path

from annotate import unpack_genome
from loadTT.bam import getReads, pileup_last_position

def getProPositions(dataframe:pd.DataFrame,config:dict) -> pd.DataFrame:
	data = {'chromosome':[],'strand':[],'gene':[],'pos':[],'value':[]}

	# Get chromosome size
	pro_path = Path(config['files']['PRO-seq'])

	# Unpack genome
	genome = unpack_genome(dataframe)
	
	# Iterate through genes
	for gene in genome.values():
		# Get read start/end posiitons
		if gene.strand == '+':
			read_start = min(gene.txstart)
			if gene.downstream < 0: read_stop = max(gene.txend) + config['parser']['tes']['downstream']
			else: read_stop = min(max(gene.txend) + config['parser']['tes']['downstream'],gene.downstream)
		else:
			read_start = max(min(gene.txstart) - config['parser']['tes']['downstream'],gene.upstream)
			read_stop = max(gene.txend)
	
		# Get pro-seq coverage
		proReads = getReads(pro_path,gene.chrom,gene.strand,read_start,read_stop)
		cov = pileup_last_position(proReads,gene.strand,read_start,read_stop) # This is returning TSS normalized values
		if gene.strand == '+': pos = read_start + np.arange(len(cov))
		else: pos = read_stop - np.arange(len(cov)) - 1
	
		# Subset for only positions that have coverage
		mask = cov > 0
		cov = cov[mask]
		pos = pos[mask]
	
		# Add to data array
		data['chromosome'].extend([gene.chrom for _ in cov])
		data['strand'].extend([gene.strand for _ in cov])
		data['gene'].extend([gene.gene for _ in cov])
		data['pos'].extend(pos)
		data['value'].extend(cov)
	
	# Convert repeating values into categorical data
	return pd.DataFrame({x:pd.Categorical(data[x]) if x in ['chromosome','strand','gene'] else data[x] for x in data.keys()})

def createBigWig(dataframe:pd.DataFrame,config:dict,bw_pos_path:Path,bw_neg_path:Path) -> None:
	pro_path = Path(config['files']['PRO-seq'])
	with pysam.AlignmentFile(str(pro_path),'rb') as samfile:
		# Get the reference genome information
		reference_info = cast(dict,samfile.header)['SQ']

		# Extract chromosome names and their sizes
		chrom_prop = []
		for ref in reference_info:
			chrom_prop.append((ref['SN'],ref['LN']))
	chrom_prop.sort(key=lambda x: x[1],reverse=True)
	
	data = getProPositions(dataframe,config)

	# Initialize bigwigs
	bw_pos = pyBigWig.open(str(bw_pos_path.resolve()),'w')
	bw_neg = pyBigWig.open(str(bw_neg_path.resolve()),'w')
	bw_pos.addHeader(chrom_prop,maxZooms=0)
	bw_neg.addHeader(chrom_prop,maxZooms=0)

	# Subset the data and add to bigwig file
	for strand,dataframe in data.groupby('strand'):
		group_df = dataframe.groupby('chromosome')
		for chromosome,l in chrom_prop:
			try: df = group_df.get_group(chromosome)
			except KeyError: continue

			# Sort positions and scores
			value = df['value'].to_numpy()
			pos = df['pos'].to_numpy()

			idx = np.argsort(pos)			
			value = [float(v) for v in value[idx]]
			pos = [p for p in pos[idx]]
			end = [p+1 for p in pos]
			chrom = [chromosome for _ in pos]

			if strand == '+': 
				bw_pos.addEntries(chrom, pos, ends=end, values=value)
			else: 
				bw_neg.addEntries(chrom, pos, ends=end, values=value)
	bw_pos.close()
	bw_neg.close()

def getProCov(config:dict,out_path:Path) -> None:
	# Unpack genome
	df = pd.read_csv(Path(config['files']['annotation']),sep='\t')

	data = getProPositions(df,config)

	if out_path.suffix == '.parquet': data.to_parquet(out_path,index=False)
	elif out_path.suffix == '.obj' or out_path.suffix == '.pkl': data.to_pickle(out_path)
	elif out_path.suffix == '.csv': data.to_csv(out_path,index=False)
	elif out_path.suffix == '.tsv': data.to_csv(out_path,index=False,sep='\t')
	else: # Create bigwigs
		pos = out_path.with_name(out_path.stem+'_pos.bw')
		neg = out_path.with_name(out_path.stem+'neg.bw')
		createBigWig(data,config,pos,neg)