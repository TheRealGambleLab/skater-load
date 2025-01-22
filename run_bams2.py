import logging
import argparse

from pathlib import Path

from src.loadTT import LoadingError, saveGene

def main():
	parser = argparse.ArgumentParser()
	parser.add_argument('--gene')
	parser.add_argument('--config')
	args = parser.parse_args()

	logger = logging.getLogger(__name__)
	hdr = logging.StreamHandler()
	fmt = logging.Formatter('%(asctime)s\t%(message)s','%Y-%m-%d %H:%M:%S')
	hdr.setFormatter(fmt)
	logger.addHandler(hdr)
	logger.setLevel('DEBUG')

	try:
		output = saveGene(args.gene,Path(args.config))
		event_str = 'True\t' + ''.join([f'{x},' for x in output])
		print(event_str[:-1])
	except LoadingError as e:
		logger.debug('unsolvable')
		print(e.args[0])

if __name__ == '__main__':
	main()