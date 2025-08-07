import numpy as np
import pandas as pd

from pathlib import Path
from annotate.annotation import unpack_genome

from .bam import getReads, pileup_last_position

def exonicCoverage(annotation:Path,bam_paths:list[Path],out_path:Path) -> None:

	# Read annotation file
	df = pd.read_csv(annotation,sep='\t')
	genome = unpack_genome(df)

	# Allcate dictionary to store data
	data = {x:[] for x in ['gene','exonic_length'] + [y.stem for y in bam_paths]}

	for gene in genome.values():
		# Get start/stop positions
		read_start = max(gene.txstart)
		read_stop = min(gene.txend)
		if read_start >= read_stop: continue

		# Find constitutive positions
		constitutive = np.ones(read_stop - read_start,dtype=bool)
		for i in gene.introns:
			if gene.strand == '+':
				constitutive[i[0]-read_start:i[1]-read_start] = False
			else:
				constitutive[read_stop-i[1]:read_stop-i[0]] = False

		# Get gene data
		data['gene'].append(gene.gene)
		data['exonic_length'].append(sum(constitutive))

		# Get coverage
		for ttPath in bam_paths:
			ttReads = getReads(ttPath,gene.chrom,gene.strand,read_start,read_stop)	
			tt_cov = pileup_last_position(ttReads,gene.strand,read_start,read_stop)
			data[ttPath.stem].append(np.sum(tt_cov[constitutive]))
	
	# Convert to DataFrame
	data = pd.DataFrame(data)

	# Export dataframe
	if out_path.suffix == '.parquet': data.to_parquet(out_path,index=False)
	elif out_path.suffix == '.obj' or out_path.suffix == '.pkl': data.to_pickle(out_path)
	elif out_path.suffix == '.csv': data.to_csv(out_path,index=False)
	elif out_path.suffix == '.tsv' or out_path.suffix == '.txt': data.to_csv(out_path,index=False,sep='\t')

	data.drop(columns=['gene','exonic_length'],inplace=True)
	for c in data.columns:
		print(f'{c}\t{data[c].sum()}')