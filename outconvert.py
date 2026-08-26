
# Make imports
import argparse
import os
from pathlib import Path
import time
import numpy as np
from scipy.sparse import csc_matrix, save_npz, load_npz

# A Python script that cleanly reindexes Treeline nodes via efficient Numpy/C functions, 
# compiling all binary outputs into a scipy CSC matrix and mappings file, profiling memory
def main(argv = None):

    # Formalize and parse all inputs
    parser = argparse.ArgumentParser(description = ( \
        "Efficiently reindex Treeline's nodes across output files, " + \
        "compiling all binary outputs into a CSC matrix and SNP mappings in one directory."), \
        formatter_class = argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--indir", type = str, required = True, \
        help = "Directory containing Treeline output.")
    parser.add_argument("--outdir", type = str, required = True, \
        help = "Directory for all output, runtime, logs, and memory usage files.")
    
    # Add all optional parameters to manage self-profiling and explicit I/O locations
    parser.add_argument("-skip-memory", action = "store_true", \
        help = argparse.SUPPRESS)
    parser.add_argument("-explicit", action = "store_true", \
        help = argparse.SUPPRESS)
    parser.add_argument("-in-children", type = str, default = ".", \
        help = argparse.SUPPRESS)
    parser.add_argument("-in-mappings", type = str, default = ".", \
        help = argparse.SUPPRESS)
    parser.add_argument("-in-nodes", type = str, default = ".", \
        help = argparse.SUPPRESS)
    parser.add_argument("-in-pointers", type = str, default = ".", \
        help = argparse.SUPPRESS)
    parser.add_argument("-log", type = str, default = ".", \
        help = argparse.SUPPRESS)
    parser.add_argument("-out-children", type = str, default = ".", \
        help = argparse.SUPPRESS)
    parser.add_argument("-out-csc", type = str, default = ".", \
        help = argparse.SUPPRESS)
    parser.add_argument("-out-mappings", type = str, default = ".", \
        help = argparse.SUPPRESS)
    parser.add_argument("-bufferSize", type = int, default = 10000, \
        help = "Size of children and mapping buffers during vectorized reindexing.")

    args = parser.parse_args(argv)

    # Create output directory and get the Treeline directory Path
    os.makedirs(args.outdir, exist_ok = True)
    treelinePath = str(Path(__file__).resolve().parent)

    # Resolve all IO paths
    bufferSize = args.bufferSize
    inChildrenPath, inMappingsPath, inNodesPath, inPointersPath = (args.in_children, args.in_mappings, args.in_nodes, args.in_pointers) if args.explicit else \
        (args.indir + "/children.bin", \
        args.indir + "/mappings.bin", \
        args.indir + "/nodes.bin", \
        args.indir + "/pointers.bin")
    logPath = args.log if args.explicit else (args.outdir + "/log.txt")
    outChildrenPath, outMappingsPath, outCSCPath = (args.out_children, args.out_mappings, args.out_csc) if args.explicit else (args.outdir + "/children.bin", args.outdir + "/mappings.bin", args.outdir + "/csc.npz")

    # If memory profiling is requested, re-run this script with the memory profiler
    if not args.skip_memory:
        tlOutconvertCommand = "python " + treelinePath + "/outconvert.py --indir . --outdir . -skip-memory -explicit " + \
            "-in-children " + (inChildrenPath) + " -in-mappings " + (inMappingsPath) + " -in-nodes " + (inNodesPath) + " -in-pointers " + (inPointersPath) + " " + \
            "-log " + (logPath) + " " + \
            "-out-children " + (outChildrenPath) + " -out-csc " + (outCSCPath) + " -out-mappings " + (outMappingsPath) + " " + \
            "-bufferSize " + str(bufferSize)
        fullOutconvertCommand = treelinePath + "/core/memprof.sh \"" + tlOutconvertCommand + "\" " + (args.outdir + "/memory.txt")
        print("Running command: " + fullOutconvertCommand)
        os.system(fullOutconvertCommand)
        return

    # Otherwise, set up time tracking / main logging and read in all binaries
    startTime = time.monotonic()
    logFile = open(logPath, "w")
    childrenArr = np.fromfile(inChildrenPath, dtype = np.int32)
    mappingArr = np.fromfile(inMappingsPath, dtype = np.int32)
    nodesArr = np.fromfile(inNodesPath, dtype = np.int32)
    pointersArr = np.fromfile(inPointersPath, dtype = np.int32)
    numNodes, numChildren, m = nodesArr.size, childrenArr.size, mappingArr.size

    # Derive the reindexed node ordering
    invertedNodeOrder = np.empty(int(np.max(nodesArr)) + 1)
    invertedNodeOrder[nodesArr] = np.arange(nodesArr.size, dtype = np.int32)

    # Complete main logging
    logFile.write("OUTCONVERTING TREELINE OUTPUT WITH PARAMETERS:")
    logFile.write("\n\tin-children: " + inChildrenPath)
    logFile.write("\n\tin-mappings: " + inMappingsPath)
    logFile.write("\n\tin-nodes: " + inNodesPath)
    logFile.write("\n\tin-pointers: " + inPointersPath)
    logFile.write("\n\tlog: " + logPath)
    logFile.write("\n\tout-children: " + outChildrenPath)
    logFile.write("\n\tout-csc: " + outCSCPath)
    logFile.write("\n\tout-mappings: " + outMappingsPath)
    logFile.write("\n\tnumNodes: " + str(numNodes) + " (derived from nodes)")
    logFile.write("\n\tnumChildren: " + str(numChildren) + " (derived from children)")
    logFile.write("\n\tm: " + str(m) + " (multisets, derived from mapping)")
    logFile.write("\n\tbufferSize: " + str(bufferSize))
    logFile.write("\n\n*** STARTING RUN ***\nmilliseconds\tmessage\n")
    endTime = round((time.monotonic() - startTime) * 1000)
    logFile.write((str)(endTime) + "\tREAD BINARIES AND COMPUTED NODE REORDERING.\n")
    logFile.flush()

    # Reindex and write out the children array
    endTime = round((time.monotonic() - startTime) * 1000)
    logFile.write((str)(endTime) + "\tREINDEXING CHILDREN ARRAY...\n")
    logFile.flush()
    childrenArrReindexed = np.memmap(outChildrenPath, dtype = np.int32, mode = "w+", shape = childrenArr.shape)
    for start in range(0, numChildren, bufferSize):
        end = min(start + bufferSize, numChildren)
        np.take(invertedNodeOrder, childrenArr[start : end], out = childrenArrReindexed[start : end])
        endTime = round((time.monotonic() - startTime) * 1000)
        logFile.write((str)(endTime) + "\tReindexed " + (str)(end) + " children.\n")
        logFile.flush()
    childrenArrReindexed.flush()

    # Reindex and write out the mapping array
    endTime = round((time.monotonic() - startTime) * 1000)
    logFile.write((str)(endTime) + "\tREINDEXING MAPPING ARRAY...\n")
    logFile.flush()
    mappingArrReindexed = np.memmap(outMappingsPath, dtype = np.int32, mode = "w+", shape = mappingArr.shape)
    for start in range(0, m, bufferSize):
        end = min(start + bufferSize, m)
        np.take(invertedNodeOrder, mappingArr[start : end], out = mappingArrReindexed[start : end])
        endTime = round((time.monotonic() - startTime) * 1000)
        logFile.write((str)(endTime) + "\tReindexed " + (str)(end) + " mappings.\n")
        logFile.flush()
    mappingArrReindexed.flush()

    # Derive the final CSC matrix and save
    endTime = round((time.monotonic() - startTime) * 1000)
    logFile.write((str)(endTime) + "\tCONSTRUCTING CSC MATRIX....\n")
    logFile.flush()
    finalCSCMatrix = csc_matrix((np.ones_like(childrenArr), childrenArrReindexed, pointersArr), shape = (numNodes, numNodes))
    save_npz(outCSCPath, finalCSCMatrix)
    endTime = round((time.monotonic() - startTime) * 1000)
    logFile.write((str)(endTime) + "\tOUTPUTS SAVED; OUTCONVERT COMPLETE.\n")
    logFile.write("*** ENDING RUN ***\n")
    logFile.flush()

# Drive the main function
if __name__ == "__main__":
    main()
