import yaml
import argparse

from pathlib import Path

from loadSkater.exonic import exonicCoverage

def main():
	parser = argparse.ArgumentParser()
	parser.add_argument('--annotation','-a',required=False,help='Path to annotation file')
	parser.add_argument('--bam','-b',nargs='+',required=False,help='Path to bams')
	parser.add_argument('--config','-c',required=False)
	parser.add_argument('--out',required=True)
	args = parser.parse_args()

	# Get config file
	if args.config:
		with open(args.config,'r') as file:
			config:dict = yaml.safe_load(file)
		annotation_path = Path(config['files']['annotation'])
		bams = config['files']['TT-seq']
		if isinstance(bams,(list,tuple)):
			bam_paths = [Path(x) for x in bams]
		else: bam_paths = [Path(bams)]
	else:
		annotation_path = Path(args.annotation)
		bam_paths = [Path(x) for x in args.bam]

	exonicCoverage(annotation_path,bam_paths,Path(args.out))

if __name__ == '__main__':
	main()