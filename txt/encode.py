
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
    parser.add_argument("--input-multisets", metavar = "", type = str, required = True, \
        help = "Path to input multisets, csv-formatted file.")
    parser.add_argument("--dir", metavar = "", type = str, required = True, \
        help = "Directory for all output, runtime, logs, and memory usage files.")
    
    # Add all optional parameters
    parser.add_argument("-n", metavar = "", type = int, default = -1, \
        help = "Number of haplotypes in input (0 <= ID < n) to encode.")
    parser.add_argument("-m", metavar = "", type = int, default = -1, \
        help = "Number of multisets in input to encode.")
    parser.add_argument("-k", metavar = "", type = int, default = 300, \
        help = "SNP length of Treeline window to maintain in compression.")
    parser.add_argument("-alpha", metavar = "", type = int, default = 40, \
        help = "Linear weight between prioritizing high capture count (100%%) and node recency (0%%).")
    parser.add_argument("-bufferSize", metavar = "", type = int, default = 1000, \
        help = "Length of input multisets to hold in memory at once and log.")
    args = parser.parse_args(argv)

    # Create output directory and get the Treeline directory Path
    os.makedirs(args.dir, exist_ok = True)
    treelineTxtPath = str(Path(__file__).resolve().parent)

    # Set up and run C++'s excutable command, wrapped in memory profiling
    tlEncodeCommand = treelineTxtPath + "/encode " + (args.input_multisets) + " " + \
        (args.dir + "/log-encode-record.txt") + " " + \
        (args.dir + "/out-mappings.txt") + " " + (args.dir + "/out-graph.txt") + " " + \
        str(args.n) + " " + str(args.m) + " " + \
        str(args.k) + " " + str(args.alpha) + " " + str(args.bufferSize)
    fullCommand = treelineTxtPath + "/../core/memprof.sh \"" + tlEncodeCommand + "\" " + (args.dir + "/log-encode-memory.txt")
    print("Running command: " + fullCommand)
    os.system(fullCommand)

# Drive the main function
if __name__ == "__main__":
    main()
