import os
import yaml
import pickle
import logging

from pathlib import Path

from formats import GeneSimple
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

	logger.debug('initialized')
	with open(temp_dir/'genome.db','rb') as fb:
		genome:dict[str,GeneSimple] = pickle.load(fb)
	
	# Check if gene is valid
	if gene not in genome.keys():
		raise LoadingError('key')
	
	logger.debug('valid key')
	
	# Load coverage information
	if tt_mode: data = build_simple(genome[gene],config)
	else: data = build_gene(genome[gene],config)
	logger.debug('parsed')

	# Save gene
	with open(temp_dir / (gene+'.gene'),'wb') as fb:
		pickle.dump(data,fb)
	logger.debug('saved')

	# Return event list
	return find_events(data)