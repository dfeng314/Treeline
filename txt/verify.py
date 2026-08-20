
# Make imports
import argparse
import os
from pathlib import Path

# A Python wrapper that cleanly spans Treeline's C++ interface with IO, setting up required output directories,
# defaulting to simple parameters if needed, running the C++ verification executable, and profiling memory
def main(argv = None):

    # Formalize and parse all inputs 
    parser = argparse.ArgumentParser(description = ( \
        "Efficiently verify a Treeline's encoding of sets of multisets (SNP Carrier data) with C++ machinery, " \
        "contributing to an output directory with verification runtime, logs, and memory usage."))
    parser.add_argument("--input-multisets", metavar = "", type = str, required = True, \
        help = "Path to input multisets, csv-formatted file.")
    parser.add_argument("--dir", metavar = "", type = str, required = True, \
        help = "Directory of all Treeline and output files.")

    # Add all optional parameters
    parser.add_argument("-bufferSize", metavar = "", type = int, default = 1000, \
        help = "Length of input multisets to hold in memory at once, verify, and log.")
    args = parser.parse_args(argv)

    # Create output directory and get the Treeline directory Path
    treelineTxtPath = str(Path(__file__).resolve().parent)

    # Set up and run C++'s excutable command, wrapped in memory profiling
    tlVerifyCommand = treelineTxtPath + "/verify " + (args.input_multisets) + " " + \
        (args.dir + "/out-mappings.txt") + " " + (args.dir + "/out-graph.txt") + " " + \
        (args.dir + "/log-verify-record.txt") + " " + str(args.bufferSize)
    fullCommand = treelineTxtPath + "/../core/memprof.sh \"" + tlVerifyCommand + "\" " + (args.dir + "/log-verify-memory.txt")
    print("Running command: " + fullCommand)
    os.system(fullCommand)

# Drive the main function
if __name__ == "__main__":
    main()
