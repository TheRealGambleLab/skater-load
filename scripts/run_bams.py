import logging
import argparse

from pathlib import Path

from loadSkater import LoadingError, saveGene

def main():
	parser = argparse.ArgumentParser()
	parser.add_argument('--gene',required=True)
	parser.add_argument('--config',required=True)
	parser.add_argument('--tt',action='store_true')
	args = parser.parse_args()

	logger = logging.getLogger(__name__)
	hdr = logging.StreamHandler()
	fmt = logging.Formatter('%(asctime)s\t%(message)s','%Y-%m-%d %H:%M:%S')
	hdr.setFormatter(fmt)
	logger.addHandler(hdr)
	logger.setLevel('DEBUG')

	try:
		required_events,optional_events = saveGene(args.gene,Path(args.config),args.tt)
		event_str = 'True\t' + ''.join([f'{x},' for x in required_events])[:-1]+';'+''.join([f'{x},' for x in optional_events])[:-1]
		print(event_str)
	except LoadingError as e:
		logger.debug('unsolvable')
		print(e.args[0])

if __name__ == '__main__':
	main()