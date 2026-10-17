
# Make imports
import argparse
import os
from pathlib import Path

# A Python wrapper that cleanly spans Treeline's C++ interface with IO, setting up required output directories,
# defaulting to simple parameters if needed, running the C++ encoding executable, and profiling memory
def main(argv = None):

    # Formalize and parse all inputs
    parser = argparse.ArgumentParser(description = ( \
        "Efficiently convert a vcf to sparse carrier multisets across a set of variants with metadata, " + \
        "writing ouputs, runtime, logs, and memory usage to one directory."), \
        formatter_class = argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--in-vcf", type = str, required = True, \
        help = "Path to input VCF file containing SNP Variant carrier data.")
    parser.add_argument("--outdir", type = str, required = True, \
        help = "Directory for all output, runtime, logs, and memory usage files.")
    
    # Add all optional parameters
    parser.add_argument("-region", type = str, default = ".", \
        help = "Genomic region to encode (e.g., \"chr1:0-2000000\").")
    parser.add_argument("-unphased", action = "store_true", \
        help = "Indicator for if the input VCF file contains unphased genotype data.")
    parser.add_argument("-rareFreqHomWrite", type = float, default = -1.0, \
        help = "Allele frequency below which homozygotes are explicitly recorded.")
    parser.add_argument("-profileInterval", type = int, default = 1, \
        help = "Second frequency of built-in memory profiling (<1 for no profiling).")
    args = parser.parse_args(argv)

    # Create output directory and get the Treeline directory path
    os.makedirs(args.outdir, exist_ok = True)
    treelinePath = str(Path(__file__).resolve().parent)

    # Set up and run C++'s excutable command, wrapped in memory profiling
    tlInconvertCommand = treelinePath + "/process/inconvert " + \
        (args.in_vcf) + " " + str(args.region) + " " + \
        (args.outdir + "/log.txt") + " " + \
        (args.outdir + "/carriers.bin") + " " + (args.outdir + "/metadata.txt") + " " + (args.outdir + "/pointers.bin") + " " + \
        str(args.rareFreqHomWrite) + " " + str(args.bufferSize)
    fullCommand = treelinePath + "/core/memprof.sh \"" + tlInconvertCommand + "\" " + \
        (args.outdir + "/memory.txt") + " " + str(args.profileInterval) if args.profileInterval >= 1 \
        else tlInconvertCommand
    print("Running command: " + fullCommand)
    os.system(fullCommand)

# Drive the main function
if __name__ == "__main__":
    main()
