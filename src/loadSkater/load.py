import os
import yaml
import pickle
import logging

from pathlib import Path

from formats import GeneSimple, GeneData, SkaterData
from formats.events import find_events

from .bam import LoadingError, build_simple, build_gene

def saveGene(gene:str,config_path:Path,tt_mode:bool=False) -> tuple[list[str],list[str]]:

	logger = logging.getLogger('__main__')

	logger.info(f"Job:\t{os.environ.get('SLURM_JOB_ID', None)}")
	logger.info(f"Gene:\t{gene}")
	
	with open(config_path,'r') as file:
		config = yaml.safe_load(file)
	
	if config['output']['debug']: logger.setLevel('DEBUG')

	# Initialize path
	temp_dir = Path(config['output']['directory']) / 'temp'
	gene_path = temp_dir / (gene+'.gene')

	logger.debug('initialized')
	with open(temp_dir/'genome.db','rb') as fb:
		genome:dict[str,GeneSimple] = pickle.load(fb)

	# Check if gene is valid
	if gene not in genome.keys():
		raise LoadingError('key')
	
	logger.debug('valid key')

	# Check if gene was previously loaded:
	try:
		# Load data from file
		with open(gene_path,'rb') as fb:
			data:GeneData|SkaterData = pickle.load(fb)
		
		# Check gene is correct gene
		if data.gene != gene: raise TypeError('wrong gene')
		
		# Confirm gene is correct format
		if tt_mode and not isinstance(data,GeneData): raise TypeError('wrong mode')
		elif not tt_mode and not isinstance(data,SkaterData): raise TypeError('wrong mode')
		
		logger.debug('Loaded coverage from file')
		
		# Calculate events
		events = find_events(data)
	except (FileNotFoundError, PermissionError, TimeoutError, EOFError, pickle.UnpicklingError, ImportError, TypeError, AttributeError):
		# Load coverage information
		if tt_mode:
			if isinstance(config['files']['TT-seq'],(list,tuple)):
				if not isinstance(config['experimental']['label'],(list,tuple)):
					raise LoadingError('config')
				n_tt = len(config['files']['TT-seq'])
				n_label = len(config['experimental']['label'])
				n_scale = len(config['experimental']['scale_factor'])
				if not (n_tt == n_label == n_scale):
					raise LoadingError('config')
			data = build_simple(genome[gene],config)
		else:
			n_bams = len(config['files']['bam'])
			n_times = len(config['experimental']['times'])
			n_beta = len(config['experimental']['beta'])
			n_gamma = len(config['experimental']['gamma'])
			if not (n_bams == n_times == n_beta == n_gamma):
				raise LoadingError('config')
			data = build_gene(genome[gene],config)
		logger.debug('parsed')

		# Save gene
		with open(gene_path,'wb') as fb:
			pickle.dump(data,fb)
		logger.debug('saved')

		events = find_events(data)

	# Return event list
	return events
