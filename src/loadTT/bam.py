import pysam
import logging
import numpy as np

from pathlib import Path
from copy import deepcopy
from collections import defaultdict

from typing import cast
from formats import GeneData, GeneSimple

class LoadingError(Exception): pass

def group(sites:np.ndarray|list[int],spacing:int,small:bool) -> np.ndarray:
	"""
	group clusters sites into together based on spacing

	Inputs:
	sites : list of sites to cluster
	spacing : minimum distance between sites to cluster together
	small : group sites to smallest number (bool) (False is largest)

	Returns:
	res : numpy array of sites
	"""
	temp = deepcopy(sites)
	temp.sort()

	res = []
	g = 0 # grouped index
	if small:
		for i in range(len(temp)-1):		
			if temp[i+1] - temp[i] > spacing:
				res.append(temp[g])
				g = i+1
	else:
		for i in range(len(temp)-1):		
			if temp[i+1] - temp[i] > spacing:
				res.append(temp[g])
			g = i+1
	res.append(temp[g])
	return np.array(res)

def getReads(file:Path,chr:str,strand:str,start:int,stop:int) -> dict[str,list[pysam.AlignedSegment]]:
	"""
	getReads reads the bamFile and returns reads within the given interval
	
	Inputs:
	file : path to bam file
	chr : chromosome
	strand : strand
	start : coordinate for first nucleotide to load
	stop : coordinate for final nucleotide to load (not loaded)

	Returns:
	reads : {read_name : [read_1, read_2]}
	"""
	# NOTE: Pysam coordinates are 0-based (using python conventions)
	logger = logging.getLogger('__main__')
	read_pairs:dict[str|None, list[pysam.AlignedSegment|None]] = defaultdict(lambda : [None, None])

	# Get reads from interval
	with pysam.AlignmentFile(str(file),'rb') as samFile:
		if stop == -1: stop = samFile.get_reference_length(chr)
		for x in samFile.fetch(chr,start,stop):
			if not x.is_proper_pair: continue
			if x.is_duplicate: continue
			if x.is_qcfail: continue
			if strand == '+': 
				if  (x.is_read1 and x.is_reverse and x.mate_is_forward):
					read_pairs[x.query_name][0] = x
				elif (x.is_read2 and x.is_forward and x.mate_is_reverse):
					read_pairs[x.query_name][1] = x
			else:
				if (x.is_read1 and x.is_forward and x.mate_is_reverse):
					read_pairs[x.query_name][0] = x
				elif (x.is_read2 and x.is_reverse and x.mate_is_forward):
					read_pairs[x.query_name][1] = x
					x.reference_start
	
	# Remove reads whose mate isn't mapped within the correct interval
	counter = 0
	out_reads = {}
	for x,y in read_pairs.items():
		if y[0] == None or y[1] == None: counter += 1
		else: out_reads[x] = y
	logger.debug(f"failed {counter} reads of {2*len(read_pairs.keys())}")

	return out_reads

def get_last_position(read_1:pysam.AlignedSegment,read_2:pysam.AlignedSegment,strand:str,tss:int) -> int:
	positions = [read_1.reference_start,read_1.reference_end,read_2.reference_start,read_2.reference_end]
	if strand == '+': norm = max(positions)-tss
	else: norm = tss-min(positions)
	if norm >= 0: return norm
	else: raise IndexError

def pileup_last_position(reads:dict[str,list[pysam.AlignedSegment]],strand:str,read_start:int,read_stop:int) -> np.ndarray:
	# Convert PRO-seq reads to positional coverage
	cov = np.zeros(read_stop - read_start,int)
	if strand == '+': tss = read_start
	else: tss = read_stop
	for x in reads.values():
		try: cov[get_last_position(x[0],x[1],strand,tss)] += 1
		except IndexError: continue
	return cov

def get_splicing_status(introns_relative:list[tuple[int,int]],ttReads:dict[str,list[pysam.AlignedSegment]],ttPath:Path,tss_absolute:int,strand:str,tt_skip_length:int,max_distance:int) -> dict[tuple[int,int],tuple[np.ndarray,np.ndarray]]:
	intron_status = {i:[[],[]] for i in introns_relative} # {(start,stop): [[coordinate], [status (0 or 1)]]}
	with pysam.AlignmentFile(str(ttPath),'rb') as samfile:
		for read_pair in ttReads.values():
			# Get normalized positions of reads
			if strand == '+':
				pos_0 = [read_pair[0].reference_start - tss_absolute,cast(int,read_pair[0].reference_end) - tss_absolute]
				pos_1 = [read_pair[1].reference_start - tss_absolute,cast(int,read_pair[1].reference_end) - tss_absolute]
				jct_0 = [(i[0] - tss_absolute,i[1] - tss_absolute) for i in samfile.find_introns([read_pair[0]]).keys() if (i[1]-i[0])>tt_skip_length]
				jct_1 = [(i[0] - tss_absolute,i[1] - tss_absolute) for i in samfile.find_introns([read_pair[1]]).keys() if (i[1]-i[0])>tt_skip_length]
			else:
				pos_0 = [tss_absolute - read_pair[0].reference_start,tss_absolute - cast(int,read_pair[0].reference_end)]
				pos_1 = [tss_absolute - cast(int,read_pair[1].reference_end),tss_absolute - cast(int,read_pair[1].reference_end)]
				jct_0 = [(tss_absolute - i[1],tss_absolute - i[0]) for i in samfile.find_introns([read_pair[0]]).keys() if (i[1]-i[0])>tt_skip_length]
				jct_1 = [(tss_absolute - i[1],tss_absolute - i[0]) for i in samfile.find_introns([read_pair[1]]).keys() if (i[1]-i[0])>tt_skip_length]

			pos_0.sort()
			pos_1.sort()
			jct_0.sort(key=lambda x: (x[1],x[0]))
			jct_1.sort(key=lambda x: (x[1],x[0]))

			# Find location of last nt
			if pos_0[1] > pos_1[1]: final = pos_0[1]
			else: final = pos_1[1]

			# Skip if the final position of the read is past the end of the optimization window.
			if final >= max_distance: continue

			# Determine junctional information
			for i,x in intron_status.items():
				# Check read_0 against junctions
				contains_jct = False
				missing_jct = False
				# Check read_0
				if (pos_0[0] < i[1]) and (pos_0[1] >= i[1]) and (i[1] < final):
					if i in jct_0: contains_jct = True
					else: missing_jct = True
				
				# Check read_1
				if (pos_1[0] < i[1]) and (pos_1[1] >= i[1]) and (i[1] < final):
					if i in jct_1: contains_jct = True
					else: missing_jct = True
				
				# Add to list
				if contains_jct and not missing_jct:
					x[0].append(final)
					x[1].append(True)
				elif missing_jct and not contains_jct:
					x[0].append(final)
					x[1].append(False)

	# Save as numpy arrays
	return {i: (np.array(x[0]),np.array(x[1])) for i,x in intron_status.items()}

def maskPileup(path:Path,chrom:str,strand:str,start:int,stop:int) -> np.ndarray:
	# Allocate array 
	mask = np.zeros(stop - start)

	# Get reads from interval
	with pysam.AlignmentFile(str(path),'rb') as samFile:
		if stop == -1: stop = samFile.get_reference_length(chrom)
		for x in samFile.fetch(chrom,start,stop):
			if not x.is_proper_pair: continue
			if x.is_duplicate: continue
			if x.is_qcfail: continue
			
			# Get position of read
			if strand == '+': idx = x.reference_end
			else: idx = x.reference_start

			# Add read to mask
			try: mask[idx] += 1
			except IndexError: continue
	
	# Flip negative strand
	if strand == '-': mask = mask[::-1]
	return mask

def getMask(mask_source:str|list[str],chrom:str,strand:str,start:int,stop:int) -> np.ndarray:
	if type(mask_source) == str: maskPath = Path(mask_source)
	elif type(mask_source) == list:
		if strand == '+': maskPath = Path(mask_source[0])
		else: maskPath = Path(mask_source[1])
	else: raise LoadingError('mask path')
	
	if maskPath.suffix == '.bam':
		mask = maskPileup(maskPath,strand,chrom,start,stop)
	else: raise LoadingError('Invalid Mask')
	
	return mask

def singleTTparse(ttPath:Path,geneProp:GeneSimple,read_start:int,read_stop:int,config:dict,tss_absolute:int,group_TES:np.ndarray) -> tuple[np.ndarray,dict[tuple[int,int],tuple[np.ndarray,np.ndarray]]]:
	tt_skip_length = config['parser']['intron']['skip_length']
	ttReads = getReads(ttPath,geneProp.chrom,geneProp.strand,read_start,read_stop)	
	tt_cov = pileup_last_position(ttReads,geneProp.strand,read_start,read_stop)

	# Confirm sufficeint TT-seq coverage
	if sum(tt_cov)/len(tt_cov) < config['parser']['cov']['TT-seq']:
		raise LoadingError('TT')

	# Get introns:
	if config['parser']['intron']['alt_intron']:
		# Define introns based on TTseq
		rna_junctions = defaultdict(int)
		with pysam.AlignmentFile(str(ttPath),'rb') as samfile:
			for x in ttReads.values():
				for i in samfile.find_introns(x): rna_junctions[i] += 1
		rna_junctions = dict(rna_junctions)

		# Filter by length and read counts
		introns = [(i[0],i[1]) for i,c in rna_junctions.items() if ((i[1]-i[0]) > config['parser']['intron']['min_length']) and (c > config['parser']['intron']['min_reads'])]
	else: introns = geneProp.introns

	# Get relative positions of introns
	if geneProp.strand == '+': introns_relative = [(i[0]- tss_absolute,i[1]-tss_absolute) for i in introns if i[0] > tss_absolute and i[1] < max(group_TES)]
	else: introns_relative = [(tss_absolute - i[1],tss_absolute - i[0]) for i in introns if i[0] > min(group_TES) and i[1] < tss_absolute]
	introns_relative.sort(key=lambda x: (x[1],x[0]))

	# Get splicing status
	intron_status = get_splicing_status(introns_relative,ttReads,ttPath,tss_absolute,geneProp.strand,tt_skip_length,read_stop-read_start)

	return tt_cov,intron_status

def multiTTparse(ttPaths:list[Path],geneProp:GeneSimple,read_start:int,read_stop:int,config:dict,tss_absolute:int,group_TES:np.ndarray) -> tuple[list[np.ndarray],list[dict[tuple[int,int],tuple[np.ndarray,np.ndarray]]]]:
	if config['parser']['intron']['alt_intron']: raise LoadingError('Alt_Intron_Multi_TT')
	
	# Load coverage
	all_cov = []
	all_splice = []
	for path in ttPaths:
		tt_cov,intron_status = singleTTparse(path,geneProp,read_start,read_stop,config,tss_absolute,group_TES)
		all_cov.append(tt_cov)
		all_splice.append(intron_status)

	return all_cov, all_splice

def build_simple(geneProp:GeneSimple,config:dict) -> GeneData:
	# Get Paths to all necessary files
	proPath = Path(config['files']['PRO-seq'])
	if geneProp.strand == '+':
		read_start = min(geneProp.txstart)
		if geneProp.downstream < 0: read_stop = max(geneProp.txend) + config['parser']['tes']['downstream']
		else: read_stop = min(max(geneProp.txend) + config['parser']['tes']['downstream'],geneProp.downstream)
		group_TSS = group(geneProp.txstart,config['parser']['tss']['spacing'],True)
		group_TES = group(geneProp.txend,config['parser']['tes']['spacing'],False)
		normalized_TSS = group_TSS - read_start
	else:
		read_start = max(min(geneProp.txstart) - config['parser']['tes']['downstream'],geneProp.upstream)
		read_stop = max(geneProp.txend)
		group_TSS = group(geneProp.txend,config['parser']['tss']['spacing'],False)
		group_TES = group(geneProp.txstart,config['parser']['tes']['spacing'],True)
		normalized_TSS = read_stop - group_TSS

	# Get pro-seq coverage
	proReads = getReads(proPath,geneProp.chrom,geneProp.strand,read_start,read_stop)
	pro_cov = pileup_last_position(proReads,geneProp.strand,read_start,read_stop)
	del proReads

	# Get TSS parameters
	distance = config['parser']['tss']['distance']
	threshold = config['parser']['tss']['threshold']

	# Calculate score for TSS
	tss_score = np.array([np.sum(pro_cov[i:i+distance]) for i in normalized_TSS])

	# Identify primary TSS based on score
	norm_tss_pos = 0
	for i in range(1,len(tss_score)):
		if (1-threshold)*tss_score[i] > tss_score[norm_tss_pos]:
			if threshold*tss_score[i] > tss_score[norm_tss_pos]: norm_tss_pos = i
			else: raise LoadingError('tss')
	
	# Get position of primary tss
	tss_absolute:int = group_TSS[norm_tss_pos]

	# Set new read_start/_stop based on new TSS
	if geneProp.strand == '+': read_start = tss_absolute
	else: read_stop = tss_absolute

	# Trim PRO-seq coverage to match primary TSS
	pro_cov = pro_cov[normalized_TSS[norm_tss_pos]:]
	# Confirm sufficient PRO-seq coverage
	if sum(pro_cov)/len(pro_cov) < config['parser']['cov']['PRO-seq']:
		raise LoadingError('PRO')
	
	# Get relative positions of TES
	if geneProp.strand == '+': cps_relative = [c - tss_absolute for c in group_TES if c > tss_absolute]
	else: cps_relative = [tss_absolute - c for c in group_TES if c < tss_absolute]
	if len(cps_relative) < 0:
		raise LoadingError('cps')
	cps_relative.sort()

	# Check if coverage is sufficient for bounds
	middle_distance = config['parser']['distance']
	cps_idx = np.min(cps_relative)
	pause_idx = np.argmax(pro_cov[:int(cps_idx/2)])
	mid_gene_pro = pro_cov[(pause_idx+100):(cps_idx-100)]
	if len(mid_gene_pro) < (middle_distance - 200):
		raise LoadingError('length')
	if np.sum(mid_gene_pro) < 3:
		raise LoadingError('pro')

	# Get TT-seq reads
	if isinstance(config['files']['TT-seq'],(list,tuple)): 
		tt_cov,intron_status = multiTTparse([Path(x) for x in config['files']['TT-seq']],geneProp,read_start,read_stop,config,tss_absolute,group_TES)
	else: 
		tt_cov,intron_status = singleTTparse(Path(config['files']['TT-seq']),geneProp,read_start,read_stop,config,tss_absolute,group_TES)

	# Read mask
	if config['files']['Mask'] == None:  mask = np.array([])
	else: mask = getMask(config['files']['Mask'],geneProp.chrom,geneProp.strand,read_start,read_stop)

	return GeneData(gene = geneProp.gene, chrom = geneProp.chrom, strand = geneProp.strand, tss = tss_absolute, introns = intron_status, cps = np.array(cps_relative), pro = pro_cov, tt = tt_cov, mask = mask)
