
# Make imports
import argparse
import mmap
import os
from pathlib import Path
import time
import numpy as np
import h5py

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
    parser.add_argument("-out-h5", type = str, default = ".", \
        help = argparse.SUPPRESS)
    parser.add_argument("-bufferSize", type = int, default = 10000, \
        help = "Size of children and mapping buffers during vectorized reindexing.")
    parser.add_argument("-profileInterval", type = int, default = 1, \
        help = "Second frequency of built-in memory profiling (<1 for no profiling).")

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
    outH5Path = args.out_h5 if args.explicit else (args.outdir + "/out-h5.h5")

    # If memory profiling is requested, re-run this script with the memory profiler
    if args.profileInterval >= 1:
        tlOutconvertCommand = "python " + treelinePath + "/outconvert.py --indir . --outdir . -explicit " + \
            "-in-children " + (inChildrenPath) + " -in-mappings " + (inMappingsPath) + " -in-nodes " + (inNodesPath) + " -in-pointers " + (inPointersPath) + " " + \
            "-log " + (logPath) + " " + \
            "-out-h5 " + (outH5Path) + " " + \
            "-bufferSize " + str(bufferSize) + " " + \
            "-profileInterval 0"
        fullOutconvertCommand = treelinePath + "/core/memprof.sh \"" + tlOutconvertCommand + "\" " + (args.outdir + "/memory.txt") + " " + str(args.profileInterval)
        print("Running command: " + fullOutconvertCommand)
        os.system(fullOutconvertCommand)
        return

    # Otherwise, set up time tracking / main logging and read in all binaries
    startTime = time.monotonic()
    intSize = np.dtype(np.int32).itemsize
    logFile = open(logPath, "w")
    childrenFile = open(inChildrenPath, "rb")
    mappingsFile = open(inMappingsPath, "rb")
    nodesArr = np.fromfile(inNodesPath, dtype = np.int32)
    pointersFile = open(inPointersPath, "rb")
    n, m = nodesArr[0], os.path.getsize(inMappingsPath) // intSize
    numNodes, numChildren = nodesArr.size, os.path.getsize(inChildrenPath) // intSize

    # Design a helper function to log a timmed message
    def logTimedMessage(logFile, startTime, message):
        endTime = round((time.monotonic() - startTime) * 1000)
        logFile.write((str)(endTime) + "\t" + message + "\n")
        logFile.flush()

    # Complete main logging
    logFile.write("OUTCONVERTING TREELINE OUTPUT WITH PARAMETERS:")
    logFile.write("\n\tin-children: " + inChildrenPath)
    logFile.write("\n\tin-mappings: " + inMappingsPath)
    logFile.write("\n\tin-nodes: " + inNodesPath)
    logFile.write("\n\tin-pointers: " + inPointersPath)
    logFile.write("\n\tlog: " + logPath)
    logFile.write("\n\tout-h5: " + outH5Path)
    logFile.write("\n\tn: " + str(n) + " (derived from nodes)")
    logFile.write("\n\tm: " + str(m) + " (multisets, derived from mapping)")
    logFile.write("\n\tnumNodes: " + str(numNodes) + " (derived from nodes)")
    logFile.write("\n\tnumChildren: " + str(numChildren) + " (derived from children)")
    logFile.write("\n\tbufferSize: " + str(bufferSize))
    logFile.write("\n\n*** STARTING RUN ***\nmilliseconds\tmessage\n")
    logTimedMessage(logFile, startTime, "READ BINARIES.")

    # Derive the reindexed node ordering
    invertedNodeOrder = np.empty(int(np.max(nodesArr)) + 2)
    invertedNodeOrder[nodesArr] = np.arange(nodesArr.size, dtype = np.int32)
    invertedNodeOrder[-1] = -1
    logTimedMessage(logFile, startTime, "COMPUTED NODE REORDERING.")

    # Set up the resulting h5 file, basic metadata, and buffer
    h5File = h5py.File(outH5Path, "w")
    h5File.attrs["n"], h5File.attrs["m"] = n, m
    h5File.attrs["numNodes"], h5File.attrs["numChildren"] = numNodes, numChildren
    bufferSpace = np.empty(min(bufferSize, numNodes, numChildren), dtype = np.int32)

    # Set up indices, pointer, and mapping h5 datasets
    h5Indices = h5File.create_dataset("indices", shape = (numChildren,),
        dtype = np.int32, compression = "gzip",
        shuffle = True, chunks = (bufferSize,))
    h5Pointers = h5File.create_dataset("indptr", shape = (numNodes + 1,),
        dtype = np.int64, compression = "gzip",
        shuffle = True, chunks = (bufferSize,))
    h5Mappings = h5File.create_dataset("mappings", shape = (m,),
        dtype = np.int32, compression = "gzip",
        shuffle = True, chunks = (bufferSize,))
    logTimedMessage(logFile, startTime, "CREATED H5 DATASETS.")

    # Reindex and write out the children array to h5 indices
    logTimedMessage(logFile, startTime, "REINDEXING CHILDREN ARRAY INTO H5 INDICES...")
    for start in range(0, numChildren, bufferSize):
        end = min(start + bufferSize, numChildren)
        childrenSlice = np.fromfile(childrenFile, dtype = np.int32, count = bufferSize)
        np.take(invertedNodeOrder, childrenSlice, out = bufferSpace[ : (end - start)])
        h5Indices[start : end] = bufferSpace[ : (end - start)]
        logTimedMessage(logFile, startTime, "Reindexed " + (str)(end) + " children.")
        
    # Write the pointer array to h5 pointers
    logTimedMessage(logFile, startTime, "WRITING POINTER ARRAY TO H5 POINTERS...")
    for start in range(0, numNodes + 1, bufferSize):
        end = min(start + bufferSize, numNodes + 1)
        pointersSlice = np.fromfile(pointersFile, dtype = np.int64, count = bufferSize)
        h5Pointers[start : end] = pointersSlice
        logTimedMessage(logFile, startTime, "Written " + (str)(end) + " pointers.")

    # Reindex and write out the mapping array
    logTimedMessage(logFile, startTime, "REINDEXING MAPPING ARRAY INTO H5 MAPPING...")
    for start in range(0, m, bufferSize):
        end = min(start + bufferSize, m)
        mappingSlice = np.fromfile(mappingsFile, dtype = np.int32, count = bufferSize)
        np.take(invertedNodeOrder, mappingSlice, out = bufferSpace[ : (end - start)])
        h5Mappings[start : end] = bufferSpace[ : (end - start)]
        logTimedMessage(logFile, startTime, "Reindexed " + (str)(end) + " mappings.")

    # Complete the h5 file and return
    h5File.close()
    logTimedMessage(logFile, startTime, "OUTPUTS SAVED; OUTCONVERT COMPLETE.")
    logFile.write("*** ENDING RUN ***\n")
    logFile.flush()
    logFile.close()
    childrenFile.close()
    mappingsFile.close()
    pointersFile.close()

# Drive the main function
if __name__ == "__main__":
    main()
