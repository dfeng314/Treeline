
# Make imports
import argparse
import os
from pathlib import Path

# A Python wrapper that cleanly spans Treeline's C++ interface with IO, removing unnecessary nodes,
# reading from raw Treeline output, profiling memory
def main(argv = None):

    # Formalize and parse all inputs
    parser = argparse.ArgumentParser(description = ( \
        "Verify Treeline output agaisnt multiset input," + \
        "ouputting logs and memory usage to one directory."), \
        formatter_class = argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--indir", type = str, required = True, \
        help = "Path to input directory containing raw multiset input.")
    parser.add_argument("--tldir", type = str, required = True, \
        help = "Path to input directory containing Treeline output.")
    parser.add_argument("--outdir", type = str, required = True, \
        help = "Directory for all runtime and logs files.")
    
    # Add all optional parameters
    parser.add_argument("-bufferSize", type = int, default = 1000, \
        help = "Frequency of input carrier sets to log.")
    parser.add_argument("-profileInterval", type = int, default = 1, \
        help = "Second frequency of built-in memory profiling (<1 for no profiling).")
    args = parser.parse_args(argv)

    # Create output directory and get the Treeline directory Path
    os.makedirs(args.outdir, exist_ok = True)
    treelinePath = str(Path(__file__).resolve().parent)

    # Set up and run C++'s excutable command, wrapped in memory profiling
    tlVerifyCommand = treelinePath + "/process/verify " + \
        (args.indir + "/carriers.bin") + " " + (args.indir + "/metadata.txt") + " " + (args.indir + "/pointers.bin") + " " + \
        (args.tldir + "/children.bin") + " " + (args.tldir + "/mappings.bin") + " " + (args.tldir + "/nodes.bin") + " " + (args.tldir + "/pointers.bin") + " " + \
        (args.outdir + "/log.txt") + " " + \
        str(args.bufferSize)
    fullCommand = treelinePath + "/core/memprof.sh \"" + tlVerifyCommand + "\" " + \
        (args.outdir + "/memory.txt") + " " + str(args.profileInterval) if args.profileInterval >= 1 \
        else tlVerifyCommand
    print("Running command: " + fullCommand)
    os.system(fullCommand)

# Drive the main function
if __name__ == "__main__":
    main()
