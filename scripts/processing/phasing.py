#takes bam as input and returns log2 per bin mean cov
import pysam
import numpy as np
import pandas as pd
import argparse

#argparse
parser = argparse.ArgumentParser()
parser.add_argument('--file', type=str, required=True)
parser.add_argument('--binsize', type=int, required=True)
parser.add_argument('--output', type=str, required=True)
args = parser.parse_args()

bam =args.file
bin_size =args.binsize
outpath =args.output


#takes chromosome length and create bins of chosen length, last bin contains the remaining bases,
# if readlength is not a multiple of binsize; 0 indexed as always
def make_bins(chrom_length, binsize):
    bins = []
    for i in range(-1, chrom_length, binsize):  # start at -1 to adhere to 0 indexing
        bins.append([i + 1, i + binsize])
    bins.append([i + 1, chrom_length - 1])
    return(bins)


#counts per bin coverages and sums them together, divide by binsize to make a mean per base coverage,
#log2 transformed, returns list of list with chr,start,end,number of bases covered, log2meanperbase
#also counts haplotagged reads and returns the propotion of hap1 and hap2 for phasing purposes
def calc_cov_stats(bamfile,bin_size,reference):
    stats_list = []
    for chr in list(reference.keys()):
        print("processing " + chr)
        for bin in make_bins(reference[chr],bin_size):
            all_bases_count = 0
            hap1_count = 0
            hap2_count = 0
            ##iterate through all pileupcolumns and count
            for pileupcolumn in bamfile.pileup(chr, start=bin[0], end=bin[1], max_depth=50000):


                all_bases_count += pileupcolumn.nsegments

                #now filter for the haplotag and iterate through all reads
                for read in pileupcolumn.pileups:
                    try:
                        hp_tag = read.alignment.get_tag('HP')
                        if hp_tag == 1:
                            hap1_count += 1
                        elif hp_tag == 2:
                            hap2_count += 1
                    except KeyError:
                        pass



            n_bases_covered = all_bases_count
            log2_mean_per_base_cov = np.log2( n_bases_covered / (bin[1]-bin[0])) if n_bases_covered > 0 else np.nan

            hap1_proportion = hap1_count / (hap2_count + hap1_count) if (hap2_count + hap1_count) > 0 else np.nan

            stats_list.append([chr,bin[0],bin[1],n_bases_covered,log2_mean_per_base_cov,hap1_count,hap2_count,hap1_proportion,1-hap1_proportion])
    return(stats_list)

def main():
    bamfile = pysam.AlignmentFile(bam, "rb")
    reference = dict(zip(bamfile.references, bamfile.lengths))
    cov_stats = calc_cov_stats(bamfile, bin_size, reference)
    df = pd.DataFrame(cov_stats, columns=['chr', 'start', 'end', 'n_bases_covered', 'log2_mean_cov','hap1_count','hap2_count','hap1_proportion','hap2_proportion'])
    with open(outpath, 'w', newline='') as file:
        df.to_csv(file, header=True, index=False, sep="\t")

if __name__ == '__main__':
    main()



