import yaml
import argparse
import pandas as pd

from pathlib import Path

from loadSkater.pro import getProCov

def main():
	parser = argparse.ArgumentParser()
	parser.add_argument('--config')
	parser.add_argument('--out')
	args = parser.parse_args()

	# Get config file
	with open(args.config,'r') as file:
		config:dict = yaml.safe_load(file)

	getProCov(config,Path(args.out))

if __name__ == '__main__':
	main()