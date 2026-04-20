import pysam
import logging
import numpy as np

from pathlib import Path
from copy import deepcopy
from collections import defaultdict

from formats import GeneData, GeneSimple, SkaterData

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

def getReads(file:str,chr:str,strand:str,start:int,stop:int) -> list[pysam.AlignedSegment]:
	# NOTE: Pysam coordinates are 0-based (using python conventions)
	reads = []
	with pysam.AlignmentFile(file,'rb') as samFile:
		if stop == -1: stop = samFile.get_reference_length(chr)
		for x in samFile.fetch(chr,start,stop):
			if not x.is_proper_pair: continue
			if x.is_qcfail: continue
			if strand == '+': 
				if  (x.is_read1 and x.is_reverse and x.mate_is_forward) or (x.is_read2 and x.is_forward and x.mate_is_reverse):
					reads.append(x)
			else:
				if (x.is_read1 and x.is_forward and x.mate_is_reverse) or (x.is_read2 and x.is_reverse and x.mate_is_forward):
					reads.append(x)
	return reads

def getReadPairs(file:Path,chr:str,strand:str,start:int,stop:int) -> dict[str,list[pysam.AlignedSegment]]:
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

def get_relative_read_positions(read:pysam.AlignedSegment,strand:str,tss_absolute:int) -> np.ndarray:
	positions = np.asarray(read.get_reference_positions(),dtype=int)
	if strand == '+': return np.unique(positions - tss_absolute)
	else: return np.unique((tss_absolute - 1) - positions)

def get_read_last_position(read:pysam.AlignedSegment,strand:str,tss_absolute:int) -> int:
	positions = get_relative_read_positions(read,strand,tss_absolute)
	if len(positions) == 0: raise IndexError
	return int(np.max(positions))

def pileup_last_position(reads:dict[str,list[pysam.AlignedSegment]],strand:str,read_start:int,read_stop:int) -> np.ndarray:
	# Convert PRO-seq reads to positional coverage
	cov = np.zeros(read_stop - read_start,int)
	if strand == '+': tss = read_start
	else: tss = read_stop
	for x in reads.values():
		try:
			idx = max(get_read_last_position(x[0],strand,tss),get_read_last_position(x[1],strand,tss))
			if 0 <= idx < len(cov): cov[idx] += 1
		except IndexError: continue
	return cov

def coveragePileup(start:int,stop:int,strand:str,reads:list[pysam.AlignedSegment]) -> np.ndarray:
	counts = np.zeros(stop-start,int)
	for x in reads:
		if x.is_qcfail:
			continue
		for i in x.get_reference_positions():
			if strand == '+':
				if start <= i < stop:
					counts[int(i-start)] += 1
			else:
				if start <= i < stop:
					counts[int((stop-1)-i)] += 1
	return counts

def findIntrons(file_path:str,reads:list[pysam.AlignedSegment],txstart:int,txend:int,min_distance:int,min_cov:int,min_fraction:float) -> list[tuple[int,int]]:
	# Read introns from file
	with pysam.AlignmentFile(file_path,'rb') as samFile:
		intron_dict = samFile.find_introns(reads) # { (start,stop):# of reads}
	
	# Subset for only those within gene bounds
	intron_dict = {i:c for i,c in intron_dict.items() if i[0] > txstart and i[1] < txend}

	# Calculate maximum coverage
	max_cov = max([0]+[c for c in intron_dict.values()])

	# Find introns that meet all requirements
	introns = [i for i,c in intron_dict.items() if (abs(i[1] - i[0]) > min_distance) and (c > min_cov) and (c/max_cov > min_fraction)]

	return introns

def get_splicing_status(introns_relative:list[tuple[int,int]],reads:dict[str,list[pysam.AlignedSegment]],paths:Path,tss_absolute:int,strand:str,skip_length:int,max_distance:int) -> dict[tuple[int,int],tuple[np.ndarray,np.ndarray]]:
	intron_status = {i:[[],[]] for i in introns_relative} # {(start,stop): [[coordinate], [status (0 or 1)]]}
	with pysam.AlignmentFile(str(paths),'rb') as samfile:
		for read_pair in reads.values():
			# Get normalized junction positions of reads
			if strand == '+':
				jct_0 = [(i[0] - tss_absolute,i[1] - tss_absolute) for i in samfile.find_introns([read_pair[0]]).keys() if (i[1]-i[0])>skip_length]
				jct_1 = [(i[0] - tss_absolute,i[1] - tss_absolute) for i in samfile.find_introns([read_pair[1]]).keys() if (i[1]-i[0])>skip_length]
			else:
				jct_0 = [(tss_absolute - i[1],tss_absolute - i[0]) for i in samfile.find_introns([read_pair[0]]).keys() if (i[1]-i[0])>skip_length]
				jct_1 = [(tss_absolute - i[1],tss_absolute - i[0]) for i in samfile.find_introns([read_pair[1]]).keys() if (i[1]-i[0])>skip_length]
			jct_0.sort(key=lambda x: (x[1],x[0]))
			jct_1.sort(key=lambda x: (x[1],x[0]))

			# Get normalized read positions of introns.
			read_pos_0 = get_relative_read_positions(read_pair[0],strand,tss_absolute)
			read_pos_1 = get_relative_read_positions(read_pair[1],strand,tss_absolute)
			if len(read_pos_0) == 0 or len(read_pos_1) == 0: continue

			# Find location of last nt
			final = max(max(read_pos_0),max(read_pos_1))

			# Skip if the final position of the read is past the end of the optimization window.
			if final >= max_distance: continue

			# Determine junctional information
			for i,x in intron_status.items():
				# Check read_0 against junctions
				contains_jct = False
				missing_jct = False

				# Check read 1
				if i[1] in read_pos_0 and min(read_pos_0) < i[1]:
					if i in jct_0: contains_jct = True
					else: missing_jct = True

				# Check read 2
				if i[1] in read_pos_1 and min(read_pos_1) < i[1]:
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
	# Get reads from interval
	with pysam.AlignmentFile(str(path),'rb') as samFile:
		if stop == -1: stop = samFile.get_reference_length(chrom)
		mask = np.zeros(stop - start)
		if strand == '+': tss = start
		else: tss = stop
		for x in samFile.fetch(chrom,start,stop):
			if not x.is_proper_pair: continue
			if x.is_duplicate: continue
			if x.is_qcfail: continue

			# Add read to mask
			try:
				idx = get_read_last_position(x,strand,tss)
				if 0 <= idx < len(mask): mask[idx] += 1
			except IndexError: continue

	return mask

def getMask(mask_source:str|list[str],chrom:str,strand:str,start:int,stop:int) -> np.ndarray:
	if type(mask_source) == str: maskPath = Path(mask_source)
	elif type(mask_source) == list:
		if strand == '+': maskPath = Path(mask_source[0])
		else: maskPath = Path(mask_source[1])
	else: raise LoadingError('mask path')
	
	if maskPath.suffix == '.bam':
		mask = maskPileup(maskPath,chrom,strand,start,stop)
	else: raise LoadingError('Invalid Mask')
	
	return mask

def singleTTparse(ttPath:Path,geneProp:GeneSimple,read_start:int,read_stop:int,config:dict,tss_absolute:int,group_TES:np.ndarray) -> tuple[np.ndarray,dict[tuple[int,int],tuple[np.ndarray,np.ndarray]]]:
	tt_skip_length = config['parser']['intron']['skip_length']
	ttReads = getReadPairs(ttPath,geneProp.chrom,geneProp.strand,read_start,read_stop)	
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

def findTSS(coverage:np.ndarray,tss:np.ndarray,distance:int,mask:int,threshold:float) -> int:
	tss_score = np.array([np.sum(coverage[i+mask : i+distance+mask]) for i in tss])
	
	norm_tss_pos = 0
	for i in range(1,len(tss)):
		if (1-threshold)*tss_score[i] > tss_score[norm_tss_pos]:
			if threshold*tss_score[i] > tss_score[norm_tss_pos]: norm_tss_pos = i
			else: raise LoadingError('tss')
	return norm_tss_pos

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
	proReads = getReadPairs(proPath,geneProp.chrom,geneProp.strand,read_start,read_stop)
	pro_cov = pileup_last_position(proReads,geneProp.strand,read_start,read_stop)
	del proReads

	# Get TSS parameters
	distance = config['parser']['tss']['distance']
	threshold = config['parser']['tss']['threshold']

	# Identify primary TSS
	norm_tss_pos = findTSS(pro_cov,normalized_TSS,distance,0,threshold)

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
	if len(cps_relative) < 1:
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

def build_gene(geneProp:GeneSimple,config:dict) -> SkaterData:
	bamPath = [Path(x) for x in config['files']['bam']]

	# Get start/stop positions for loading reads
	if geneProp.strand == '+':
		read_start = min(geneProp.txstart)
		read_stop = min(max(geneProp.txend) + config['parser']['tes']['downstream'],geneProp.downstream) if geneProp.downstream > 0 else max(geneProp.txend) + config['parser']['tes']['downstream']
		group_TSS = group(geneProp.txstart,config['parser']['tss']['spacing'],True)
		group_TES = group(geneProp.txend,config['parser']['tes']['spacing'],False)
		normalized_TSS = group_TSS - read_start
	else:
		read_start = max(min(geneProp.txstart) - config['parser']['tes']['downstream'],geneProp.upstream) if geneProp.upstream > 0 else min(geneProp.txstart) - config['parser']['tes']['downstream']
		read_stop = max(geneProp.txend)
		group_TSS = group(geneProp.txend,config['parser']['tss']['spacing'],False)
		group_TES = group(geneProp.txstart,config['parser']['tes']['spacing'],True)
		normalized_TSS = read_stop - group_TSS

	# Get reads from each bam file
	read_pairs:list[dict[str,list[pysam.AlignedSegment]]] = []
	for i in range(len(bamPath)):
		read_pairs.append(getReadPairs(bamPath[i],geneProp.chrom,geneProp.strand,read_start,read_stop))
	reads = [[x for y in z.values() for x in y] for z in read_pairs]

	# Check if gene has sufficient coverage
	if all([len(reads[i])/(max(geneProp.txend)-min(geneProp.txstart)) < config['parser']['cov']['fraction'] for i in config['parser']['cov']['timepoint']]): # 5 reads/KB
		raise LoadingError('cov')

	# Calculate raw coverage for each timepoint
	cov = np.array([coveragePileup(read_start,read_stop,geneProp.strand,x) for x in reads]) # [ [coverage * nt] * timepoints]
	
	# Find primary TSS
	# NOTE: coverage is normalized to read start
	start_idx = findTSS(cov[config['parser']['tss']['timepoint']],normalized_TSS,config['parser']['tss']['distance'],config['parser']['tss']['mask'],config['parser']['tss']['threshold'])
	tss = group_TSS[start_idx]
	
	# Update CPS based on the TSS and Check gene is minimum length
	if geneProp.strand == '+':
		group_TES = group_TES[group_TES > tss]
		cps_relative = [c - tss for c in group_TES]
		if len(group_TES) == 0: raise LoadingError('tes')
		elif (max(group_TES) - tss) < config['parser']['distance']: raise LoadingError('distance')
	else:
		group_TES = group_TES[group_TES < tss]
		cps_relative = [tss - c for c in group_TES]
		if len(group_TES) == 0: raise LoadingError('tes')
		elif (tss - min(group_TES)) < config['parser']['distance']: raise LoadingError('distance')
	cps_relative.sort()
	
	# Shift coverage to primary TSS
	cov_data = cov[:,normalized_TSS[start_idx]::] #NOTE WHY USE ::?

	# Get introns
	skip_length = config['parser']['intron']['skip_length']
	if config['parser']['jct']['de_novo_introns']:
		temp_introns = set()
		for i in config['parser']['jct']['timepoint']:
			if geneProp.strand == '+': temp_introns.update(findIntrons(bamPath[i],reads[i],tss,max(group_TES),config['parser']['jct']['distance'],config['parser']['jct']['coverage'],config['parser']['jct']['fraction']))
			else: temp_introns.update(findIntrons(bamPath[i],reads[i],min(group_TES),tss,config['parser']['jct']['distance'],config['parser']['jct']['coverage'],config['parser']['jct']['fraction']))
		introns = list(temp_introns)
	else: introns = geneProp.introns

	# Find subset for introns that remain valid for the selected TSS andg et relative positions
	if geneProp.strand == '+': introns_relative = [(i[0]- tss,i[1]-tss) for i in introns if i[0] > tss and i[1] < max(group_TES)]
	else: introns_relative = [(tss - i[1],tss - i[0]) for i in introns if i[0] > min(group_TES) and i[1] < tss]
	introns_relative.sort(key=lambda x: (x[1],x[0]))

	# Calculate junction data
	jct_data = {i:[] for i in introns_relative}
	for j,p in enumerate(bamPath):
		local_intron_status = get_splicing_status(introns_relative,read_pairs[j],p,tss,geneProp.strand,skip_length,read_stop-read_start)
		for i in introns_relative:
			jct_data[i].append(local_intron_status.get(i, (np.array([],dtype=int), np.array([],dtype=bool))))

	# CLOSE FILES
	del reads

	return SkaterData(gene = geneProp.gene, chrom = geneProp.chrom, strand = geneProp.strand, tss = tss, introns = jct_data, cps = np.array(cps_relative), cov = cov_data)
