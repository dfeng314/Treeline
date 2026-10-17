
# Make imports
import argparse
import os
from pathlib import Path

# A Python wrapper that cleanly spans Treeline's C++ interface with IO, removing unnecessary nodes,
# reading from raw Treeline output, profiling memory
def main(argv = None):

    # Formalize and parse all inputs
    parser = argparse.ArgumentParser(description = ( \
        "Quickly removing degree-banned (e.g. 2x2) nodes from Treeline output, rewriting " + \
        "ouputs, runtime, logs, and memory usage to one directory."), \
        formatter_class = argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--indir", type = str, required = True, \
        help = "Path to input directory containing raw Treeline output.")
    parser.add_argument("--outdir", type = str, required = True, \
        help = "Directory for all output, runtime, logs, and memory usage files.")
    
    # Add all optional parameters
    parser.add_argument("-banned-degrees", type = str, default = "2x2-2x3-3x2", \
        help = "Indegree-outdegree pairs to ban from Treeline output (e.g., 2x2-2x3).")
    parser.add_argument("-bufferSize", type = int, default = 10000, \
        help = "Frequency of input carrier sets to log.")
    parser.add_argument("-profileInterval", type = int, default = 1, \
        help = "Second frequency of built-in memory profiling (<1 for no profiling).")
    args = parser.parse_args(argv)

    # Create output directory and get the Treeline directory Path
    os.makedirs(args.outdir, exist_ok = True)
    treelinePath = str(Path(__file__).resolve().parent)

    # Set up and run C++'s excutable command, wrapped in memory profiling
    tlReduceCommand = treelinePath + "/process/reduce " + \
        (args.indir + "/children.bin") + " " + (args.indir + "/mappings.bin") + " " + (args.indir + "/nodes.bin") + " " + (args.indir + "/pointers.bin") + " " + \
        (args.outdir + "/log.txt") + " " + \
        (args.outdir + "/children.bin") + " " + (args.outdir + "/mappings.bin") + " " + (args.outdir + "/nodes.bin") + " " + (args.outdir + "/pointers.bin") + " " + \
        (args.banned_degrees) + " " + str(args.bufferSize)
    fullCommand = treelinePath + "/core/memprof.sh \"" + tlReduceCommand + "\" " + \
        (args.outdir + "/memory.txt") + " " + str(args.profileInterval) if args.profileInterval >= 1 \
        else tlReduceCommand
    print("Running command: " + fullCommand)
    os.system(fullCommand)

# Drive the main function
if __name__ == "__main__":
    main()
