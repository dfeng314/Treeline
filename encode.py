
# Make imports
import argparse
import os
from pathlib import Path

# A Python wrapper that cleanly spans Treeline's C++ interface with IO, setting up required output directories,
# defaulting to simple parameters if needed, running the C++ encoding executable, and profiling memory
def main(argv = None):

    # Formalize and parse all inputs
    parser = argparse.ArgumentParser(description = ( \
        "Efficiently encode sets of subsets (SNP Carrier data) with Treeline's C++ machinery, " \
        "writing ouputs, runtime, logs, and memory usage to one directory."))
    parser.add_argument("--input-subsets", metavar = "", type = str, required = True, \
        help = "Path to input subsets, csv-formatted file.")
    parser.add_argument("--dir", metavar = "", type = str, required = True, \
        help = "Directory for all output, runtime, logs, and memory usage files.")
    
    # Add all optional parameters
    parser.add_argument("-n", metavar = "", type = int, default = -1, \
        help = "Number of haplotypes in input (0 <= ID < n) to encode.")
    parser.add_argument("-m", metavar = "", type = int, default = -1, \
        help = "Number of subsets in input to encode.")
    parser.add_argument("-k", metavar = "", type = int, default = 300, \
        help = "Length of Treeline window to maintain in compression.")
    parser.add_argument("-alpha", metavar = "", type = int, default = 1, \
        help = "Linear weight in Treeline's prioritization heuristic ([A, P, N] * [alpha, rho, nu]).")
    parser.add_argument("-rho", metavar = "", type = int, default = 0, \
        help = "Linear weight in Treeline's prioritization heuristic ([A, P, N] * [alpha, rho, nu]).")
    parser.add_argument("-nu", metavar = "", type = int, default = 0, \
        help = "Linear weight in Treeline's prioritization heuristic ([A, P, N] * [alpha, rho, nu]).")
    parser.add_argument("-bufferSize", metavar = "", type = int, default = 1000, \
        help = "Length of input subsets to hold in memory at once and log.")
    args = parser.parse_args(argv)

    # Create output directory and get the Treeline directory Path
    os.makedirs(args.dir, exist_ok = True)
    treelinePath = str(Path(__file__).resolve().parent)

    # Set up and run C++'s excutable command, wrapped in memory profiling
    tlEncodeCommand = treelinePath + "/encode " + (args.input_subsets) + " " + \
        (args.dir + "/log-encode-record.txt") + " " + \
        (args.dir + "/out-mappings.txt") + " " + (args.dir + "/out-graph.txt") + " " + \
        str(args.n) + " " + str(args.m) + " " + str(args.k) + " " + \
        str(args.alpha) + " " + str(args.rho) + " " + str(args.nu) + " " + str(args.bufferSize)
    fullCommand = treelinePath + "/memprof.sh \"" + tlEncodeCommand + "\" " + (args.dir + "/log-encode-memory.txt")
    print("Running command: " + fullCommand)
    os.system(fullCommand)

# Drive the main function
if __name__ == "__main__":
    main()
