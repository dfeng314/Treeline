
# Make imports
import argparse
import os
from pathlib import Path

# A Python wrapper that cleanly spans Treeline's C++ interface with IO, setting up required output directories,
# defaulting to simple parameters if needed, running the C++ encoding executable, and profiling memory
def main(argv = None):

    # Formalize and parse all inputs
    parser = argparse.ArgumentParser(description = ( \
        "Quickly removing degree-banned (e.g. 2x2) nodes from Treeline output, rewriting " + \
        "ouputs, runtime, logs, and memory usage to one directory."), \
        formatter_class = argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--indir", metavar = "", type = str, required = True, \
        help = "Path to input VCF file containing SNP Variant carrier data.")
    parser.add_argument("--outdir", metavar = "", type = str, required = True, \
        help = "Directory for all output, runtime, logs, and memory usage files.")
    
    # Add all optional parameters
    parser.add_argument("-banned-degrees", metavar = "", type = str, default = "2x2", \
        help = "Indegree-outdegree nodes to ban from Treeline output (e.g., 2x2-2x3).")
    parser.add_argument("-bufferSize", metavar = "", type = int, default = 1000, \
        help = "Frequency of input carrier sets to log.")
    args = parser.parse_args(argv)

    # Create output directory and get the Treeline directory Path
    os.makedirs(args.outdir, exist_ok = True)
    treelineVcfPath = str(Path(__file__).resolve().parent)

    # Set up and run C++'s excutable command, wrapped in memory profiling
    tlEncodeCommand = treelineVcfPath + "/reduce " + \
        (args.indir + "/out-children.bin") + " " + (args.indir + "/out-mappings.bin") + " " + \
        (args.indir + "/out-nodes.bin") + " " + (args.indir + "/out-pointers.bin") + " " + \
        (args.outdir + "/log-reduce-record.txt") + " " + \
        (args.outdir + "/out-children.bin") + " " + (args.outdir + "/out-mappings.bin") + " " + \
        (args.outdir + "/out-nodes.bin") + " " + (args.outdir + "/out-pointers.bin") + " " + \
        (args.banned_degrees) + " " + str(args.bufferSize)
    fullCommand = treelineVcfPath + "/../core/memprof.sh \"" + tlEncodeCommand + "\" " + (args.outdir + "/log-reduce-memory.txt")
    print("Running command: " + fullCommand)
    os.system(fullCommand)

# Drive the main function
if __name__ == "__main__":
    main()
