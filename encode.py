
# Make imports
import argparse
import os
from pathlib import Path

# A Python wrapper that cleanly spans Treeline's C++ encoding interface, setting up required output directories,
# reading from binary inputs, and profiling memory
def main(argv = None):

    # Formalize and parse all inputs
    parser = argparse.ArgumentParser(description = ( \
        "Efficiently encode sets of multisets (SNP Carrier data) with Treeline's C++ machinery, " + \
        "writing ouputs, runtime, logs, and memory usage to one directory."), \
        formatter_class = argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--indir", type = str, required = True, \
        help = "Path to input directory containing binary SNP variant carrier data.")
    parser.add_argument("--outdir", type = str, required = True, \
        help = "Directory for all output, runtime, logs, and memory usage files.")
    
    # Add all optional parameters
    parser.add_argument("-k", type = int, default = 1000, \
        help = "SNP length of Treeline window to maintain in compression.")
    parser.add_argument("-alpha", type = int, default = 10, \
        help = "Linear weight between prioritizing high capture count (100%%) and node recency (0%%).")
    parser.add_argument("-bufferSize", type = int, default = 1000, \
        help = "Frequency of input carrier sets to log.")
    parser.add_argument("-profileInterval", type = int, default = 1, \
        help = "Second frequency of built-in memory profiling (<1 for no profiling).")
    args = parser.parse_args(argv)

    # Create output directory and get the Treeline directory Path
    os.makedirs(args.outdir, exist_ok = True)
    treelinePath = str(Path(__file__).resolve().parent)

    # Set up and run C++'s excutable command, wrapped in memory profiling
    tlEncodeCommand = treelinePath + "/process/encode " + \
        (args.indir + "/carriers.bin") + " " + (args.indir + "/metadata.txt") + " " + (args.indir + "/pointers.bin") + " " + \
        (args.outdir + "/log.txt") + " " + \
        (args.outdir + "/children.bin") + " " + (args.outdir + "/pointers.bin") + " " + (args.outdir + "/nodes.bin") + " " + (args.outdir + "/mappings.bin") + " " + \
        str(args.k) + " " + str(args.alpha) + " " + str(args.bufferSize)
    fullCommand = treelinePath + "/core/memprof.sh \"" + tlEncodeCommand + "\" " + \
        (args.outdir + "/memory.txt") + " " + str(args.profileInterval) if args.profileInterval >= 1 \
        else tlEncodeCommand
    print("Running command: " + fullCommand)
    os.system(fullCommand)

# Drive the main function
if __name__ == "__main__":
    main()
