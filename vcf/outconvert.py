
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
    parser.add_argument("--indir", metavar = "", type = str, required = True, \
        help = "Directory containing Treeline output.")
    parser.add_argument("--outdir", metavar = "", type = str, required = True, \
        help = "Directory for all output, runtime, logs, and memory usage files.")
    
    # Add all optional parameters to manage self-profiling and explicit I/O locations
    parser.add_argument("-skip-memory", action = "store_true", \
        help = "Flag to re-run oneself with memory profiling.")
    parser.add_argument("-explicit", action = "store_true", \
        help = "Flag to explicitly use lower input/output flag locations.")
    parser.add_argument("-bufferSize", metavar = "", type = int, default = 10000, \
        help = "Size of children and mapping buffers during vectorized reindexing.")

    parser.add_argument("-log-outconvert-record", metavar = "", type = str, default = ".", \
        help = "File location of the outconverting log.")
    parser.add_argument("-in-children", metavar = "", type = str, default = ".", \
        help = "File location of Treeline children binary.")
    parser.add_argument("-in-mappings", metavar = "", type = str, default = ".", \
        help = "File location of Treeline mappings binary.")
    parser.add_argument("-in-nodes", metavar = "", type = str, default = ".", \
        help = "File location of Treeline nodes binary.")
    parser.add_argument("-in-pointers", metavar = "", type = str, default = ".", \
        help = "File location of Treeline pointers binary.")
    
    parser.add_argument("-out-children", metavar = "", type = str, default = ".", \
        help = "File location of reindexed Treeline children binary output.")
    parser.add_argument("-out-mappings", metavar = "", type = str, default = ".", \
        help = "File location of reindexed Treeline mappings binary output.")
    parser.add_argument("-out-csc", metavar = "", type = str, default = ".", \
        help = "File location of final Treeline CSC matrix output.")
    args = parser.parse_args(argv)

    # Create output directory and get the Treeline directory Path
    os.makedirs(args.outdir, exist_ok = True)
    treelineVcfPath = str(Path(__file__).resolve().parent)

    # Resolve all IO paths
    bufferSize = args.bufferSize
    logRecordPath = args.log_outconvert_record if args.explicit else (args.outdir + "/log-outconvert-record.txt")
    inChildrenPath, inMappingsPath = (args.in_children, args.in_mappings) if args.explicit else (args.indir + "/out-children.bin", args.indir + "/out-mappings.bin")
    inNodesPath, inPointersPath = (args.in_nodes, args.in_pointers) if args.explicit else (args.indir + "/out-nodes.bin", args.indir + "/out-pointers.bin")
    outChildrenPath, outMappingsPath, outCSCPath = (args.out_children, args.out_mappings, args.out_csc) if args.explicit else (args.outdir + "/out-children.bin", args.outdir + "/out-mappings.bin", args.outdir + "/out-csc.npz")

    # If memory profiling is requested, re-run this script with the memory profiler
    if not args.skip_memory:
        tlOutconvertCommand = "python " + treelineVcfPath + "/outconvert.py --indir . --outdir . -skip-memory -explicit -bufferSize " + str(bufferSize) + " " + \
            "-log-outconvert-record " + (logRecordPath) + " " + \
            "-in-children " + (inChildrenPath) + " -in-mappings " + (inMappingsPath) + " " + \
            "-in-nodes " + (inNodesPath) + " -in-pointers " + (inPointersPath) + " " + \
            "-out-children " + (outChildrenPath) + " -out-mappings " + (outMappingsPath) + " -out-csc " + (outCSCPath)
        fullOutconvertCommand = treelineVcfPath + "/../core/memprof.sh \"" + tlOutconvertCommand + "\" " + (args.outdir + "/log-outconvert-memory.txt")
        print("Running command: " + fullOutconvertCommand)
        os.system(fullOutconvertCommand)
        return

    # Otherwise, set up logging and time tracking
    logRecordFile = open(logRecordPath, "w")
    logRecordFile.write("OUTCONVERTING TREELINE OUTPUT WITH PARAMETERS:\n")
    logRecordFile.write("\tinChildrenPath: " + inChildrenPath + "\n")
    logRecordFile.write("\tinMappingsPath: " + inMappingsPath + "\n")
    logRecordFile.write("\tinNodesPath: " + inNodesPath + "\n")
    logRecordFile.write("\tinPointersPath: " + inPointersPath + "\n")
    logRecordFile.write("\tlogRecordPath: " + logRecordPath + "\n")
    logRecordFile.write("\tbufferSize: " + str(bufferSize) + "\n")
    logRecordFile.write("\toutChildrenPath: " + outChildrenPath + "\n")
    logRecordFile.write("\toutMappingsPath: " + outMappingsPath + "\n")
    logRecordFile.write("\toutCSCPath: " + outCSCPath + "\n")
    logRecordFile.write("\n*** STARTING RUN ***\nmilliseconds\tmessage\n")
    logRecordFile.flush()
    startTime = time.monotonic()

    # Read in all binaries and derive the reindexed node ordering
    endTime = round((time.monotonic() - startTime) * 1000)
    logRecordFile.write((str)(endTime) + "\tREADING BINARIES...\n")
    logRecordFile.flush()
    childrenArr = np.fromfile(inChildrenPath, dtype = np.int32)
    mappingArr = np.fromfile(inMappingsPath, dtype = np.int32)
    nodesArr = np.fromfile(inNodesPath, dtype = np.int32)
    pointersArr = np.fromfile(inPointersPath, dtype = np.int32)
    endTime = round((time.monotonic() - startTime) * 1000)
    logRecordFile.write((str)(endTime) + "\tDERIVING NODE REORDERING...\n")
    logRecordFile.flush()
    invertedNodeOrder = np.empty(int(np.max(nodesArr)) + 1)
    invertedNodeOrder[nodesArr] = np.arange(len(nodesArr), dtype = np.int32)
    numNodes = len(nodesArr)

    # Reindex and write out the children array
    endTime = round((time.monotonic() - startTime) * 1000)
    logRecordFile.write((str)(endTime) + "\tREINDEXING CHILDREN ARRAY...\n")
    logRecordFile.flush()
    childrenArrReindexed = np.memmap(outChildrenPath, dtype = np.int32, mode = "w+", shape = childrenArr.shape)
    for start in range(0, childrenArr.size, bufferSize):
        end = min(start + bufferSize, childrenArr.size)
        np.take(invertedNodeOrder, childrenArr[start : end], out = childrenArrReindexed[start : end])
        endTime = round((time.monotonic() - startTime) * 1000)
        logRecordFile.write((str)(endTime) + "\tReindexed " + (str)(end) + " children.\n")
        logRecordFile.flush()
    childrenArrReindexed.flush()

    # Reindex and write out the mapping array
    endTime = round((time.monotonic() - startTime) * 1000)
    logRecordFile.write((str)(endTime) + "\tREINDEXING MAPPING ARRAY...\n")
    logRecordFile.flush()
    mappingArrReindexed = np.memmap(outMappingsPath, dtype = np.int32, mode = "w+", shape = mappingArr.shape)
    for start in range(0, mappingArr.size, bufferSize):
        end = min(start + bufferSize, mappingArr.size)
        np.take(invertedNodeOrder, mappingArr[start : end], out = mappingArrReindexed[start : end])
        endTime = round((time.monotonic() - startTime) * 1000)
        logRecordFile.write((str)(endTime) + "\tReindexed " + (str)(end) + " mappings.\n")
        logRecordFile.flush()
    mappingArrReindexed.flush()

    # Derive the final CSC matrix and save
    endTime = round((time.monotonic() - startTime) * 1000)
    logRecordFile.write((str)(endTime) + "\tCONSTRUCTING CSC MATRIX....\n")
    logRecordFile.flush()
    finalCSCMatrix = csc_matrix((np.ones_like(childrenArr), childrenArrReindexed, pointersArr), shape = (numNodes, numNodes))
    save_npz(outCSCPath, finalCSCMatrix)
    endTime = round((time.monotonic() - startTime) * 1000)
    logRecordFile.write((str)(endTime) + "\tOUTPUTS SAVED; OUTCONVERT COMPLETE.\n")
    logRecordFile.write("*** ENDING RUN ***\n")
    logRecordFile.flush()

# Drive the main function
if __name__ == "__main__":
    main()
