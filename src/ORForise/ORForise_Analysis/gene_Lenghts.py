import argparse
from statistics import median

from ORForise.utils import warn_deprecated_path

parser = argparse.ArgumentParser()
parser.add_argument('-g', '--genome_to_compare', default='', help='Genome name used to build the default annotation path (deprecated; prefer -gff)')
parser.add_argument('-gff', '--genome_gff', default='', help='Reference annotation GFF file (default: ../Genomes/<genome>.gff relative to the working directory)')


def genome_Lengths(gff_path):
    lengths = []
    with open(gff_path, 'r') as genome_gff:
        for line in genome_gff:
            line = line.split('\t')
            try:
                if "CDS" in line[2] and len(line) == 9:
                    start = int(line[3])
                    stop = int(line[4])
                    length = stop - start + 1
                    lengths.append(length)
            except IndexError:
                # print(line)
                continue
    print("Number of Genes: " + str(len(lengths)) +
          '\tMedian Length of Genes: ' + str(median(lengths) if lengths else 0) + '\nGenes Lengths:\n' + str(lengths))


if __name__ == "__main__":
    args = parser.parse_args()
    if args.genome_gff:
        gff_path = args.genome_gff
    elif args.genome_to_compare:
        gff_path = warn_deprecated_path("../Genomes/" + args.genome_to_compare + ".gff")
    else:
        parser.error("provide -gff/--genome_gff (or -g/--genome_to_compare to use the deprecated relative default)")
    genome_Lengths(gff_path)
