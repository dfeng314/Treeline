
# Make imports
import argparse
import os
from pathlib import Path

# A Python wrapper that cleanly spans Treeline's C++ interface with IO, setting up required output directories,
# defaulting to simple parameters if needed, running the C++ encoding executable, and profiling memory
def main(argv = None):

    # Formalize and parse all inputs
    parser = argparse.ArgumentParser(description = ( \
        "Efficiently encode sets of multisets (SNP Carrier data) with Treeline's C++ machinery, " + \
        "writing ouputs, runtime, logs, and memory usage to one directory."), \
        formatter_class = argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--input-vcf", metavar = "", type = str, required = True, \
        help = "Path to input VCF file containing SNP Variant carrier data.")
    parser.add_argument("--dir", metavar = "", type = str, required = True, \
        help = "Directory for all output, runtime, logs, and memory usage files.")
    
    # Add all optional parameters
    parser.add_argument("-region", metavar = "", type = str, default = ".", \
        help = "Genomic region to encode (e.g., \"chr1:0-2000000\").")
    parser.add_argument("-unphased", action = "store_true", \
        help = "Indicator for if the input VCF file contains unphased genotype data.")
    parser.add_argument("-k", metavar = "", type = int, default = 300, \
        help = "SNP length of Treeline window to maintain in compression.")
    parser.add_argument("-alpha", metavar = "", type = int, default = 40, \
        help = "Linear weight between prioritizing high capture count (100%%) and node recency (0%%).")
    parser.add_argument("-bufferSize", metavar = "", type = int, default = 1000, \
        help = "Frequency of input carrier sets to log.")
    args = parser.parse_args(argv)

    # Create output directory and get the Treeline directory Path
    os.makedirs(args.dir, exist_ok = True)
    treelineVcfPath = str(Path(__file__).resolve().parent)

    # Set up and run C++'s excutable command, wrapped in memory profiling
    tlEncodeCommand = treelineVcfPath + "/encode " + (args.input_vcf) + " " + \
        (args.dir + "/log-encode-record.txt") + " " + \
        (args.dir + "/out-children.bin") + " " + (args.dir + "/out-pointers.bin") + " " + \
        (args.dir + "/out-nodes.bin") + " " + (args.dir + "/out-mappings.bin") + " " + (args.dir + "/out-metadata.txt") + " " + \
        str(args.region) + " " + str((int)(args.unphased)) + " " + \
        str(args.k) + " " + str(args.alpha) + " " + str(args.bufferSize)
    fullCommand = treelineVcfPath + "/../core/memprof.sh \"" + tlEncodeCommand + "\" " + (args.dir + "/log-encode-memory.txt")
    print("Running command: " + fullCommand)
    os.system(fullCommand)

# Drive the main function
if __name__ == "__main__":
    main()
