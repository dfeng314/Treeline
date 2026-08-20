
// Import basic algorithms
#pragma once
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
using namespace std;

// Import VCF reading library HSTLib
#include <htslib/hts.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/vcf.h>

// Import Treeline
#include "../core/Treeline.cpp"

// Rename types for readability
using IOMap = map<string, string>;

// A function to create a simple string representation of any arbitrary integer vector
string stringVector(const vector<int>& intVector) {
    string result; bool first = true;
    for (int x : intVector) {
        if (!first) { result += ","; }
        result += to_string(x); first = false; }
    return result;
}

// A function to build a rank function from (k, 0 <= alpha <= 100) where, given a node's multiset overlap and recent  
// multiset ID with relative scalings (multiset size and k), returns an alpha-weighted rank of overlap and recency of use
function<int(int, int, MultisetID, MultisetID)> buildRankFunction(int k, int alpha) {
    return [k, alpha](int overlap, int multisetSize, MultisetID recMultisetID, MultisetID curMultisetID) -> int {
        return 
            alpha           * (overlap) * k + 
            (100 - alpha)   * (k - (curMultisetID - recMultisetID)) * multisetSize; 
    };
}

// The function to span Treeline's interface with IO, fully encode input-formatted multisets into an output-formatted Treeline DAG
// given IO locations, a logging / reading buffer size, n, m, k, and alpha
void encode(const IOMap& ioMap, string region = ".", bool unphased = false, int k = 300, int alpha = 40, int bufferSize = 1000) {

    // TODO IMPLEMENT PHASING

    // Set up all log and output streams
    ofstream logRecordStream(ioMap.at("log-record")); if (!logRecordStream) { throw runtime_error("Unable to open log file: " + ioMap.at("log-record")); }
    ofstream outChildrenStream(ioMap.at("out-children")); if (!outChildrenStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-children")); }
    ofstream outPointersStream(ioMap.at("out-pointers")); if (!outPointersStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-pointers")); }
    ofstream outNodesStream(ioMap.at("out-nodes")); if (!outNodesStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-nodes")); }
    ofstream outMappingStream(ioMap.at("out-mappings")); if (!outMappingStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-mappings")); }
    
    // Set up and configure input VCF reader 
    bcf_srs_t* vcfReader = bcf_sr_init();
    if (!vcfReader) { throw std::runtime_error("Could not allocate HTSlib VCF reader"); }
    if (bcf_sr_set_opt(vcfReader, BCF_SR_REQUIRE_IDX) != 0) { throw runtime_error("Failed to configure reader to require an index"); }
    if (region != "." && bcf_sr_set_regions(vcfReader, region.c_str(), 0) != 0) { throw runtime_error("Failed to set region for VCF reader: " + region + " (e.g., \"chr1:0-2000000\")"); }
    if (bcf_sr_add_reader(vcfReader, ioMap.at("in-vcf").c_str()) != 1) { throw runtime_error("Failed to add VCF reader for file: " + ioMap.at("in-vcf")); }

    // Read the VCF header and get the number of samples/haplotypes
    bcf_hdr_t* vcfHeader = bcf_sr_get_header(vcfReader, 0);
    if (!vcfHeader) { bcf_sr_destroy(vcfReader); throw runtime_error("Could not read VCF header."); }
    const int n = bcf_hdr_nsamples(vcfHeader) * (unphased ? 1 : 2);

    // Set up Treeline, the rank function, and logging
    Treeline tl(n); int numTlNodes = n; int numTlEdges = 0; int numMultisetElements = 0; auto startTime = chrono::steady_clock::now(); 
    function<int(int overlap, int multisetSize, MultisetID recMultisetID, MultisetID curMultisetID)> rankFunction = buildRankFunction(k, alpha);
    logRecordStream << "ENCODING VCF WITH PARAMETERS: \n\tin-vcf = " << ioMap.at("in-vcf") << ",\n\tlog-record = " << ioMap.at("log-record") << "\n";
    logRecordStream << "\tout-children = " << ioMap.at("out-children") << ",\n\tout-pointers = " << ioMap.at("out-pointers") << "\n";
    logRecordStream << "\tout-nodes = " << ioMap.at("out-nodes") << ",\n\tout-mappings = " << ioMap.at("out-mappings") << "\n";
    logRecordStream << "\tregion = \"" << region << "\", unphased = " << (unphased ? "true" : "false") << "\n\tn (samples/haplotypes) = " << n << "\n\tk = " << k << ", alpha = " << alpha << "\n\n";
    logRecordStream << "*** STARTING RUN ***\n";
    logRecordStream << "milliseconds \t multisetid \t nodes \t edges \t unencodedsize \t compression" << endl;

    // Read variant records, unpacking each its variant carriers
    MultisetID curMultisetID = 0; int32_t* genotypes = nullptr; int capacity = 0;
    while (bcf_sr_next_line(vcfReader)) {
        bcf1_t* vcfRecord = bcf_sr_get_line(vcfReader, 0);
        int numVariantAlleles = vcfRecord->n_allele - 1;
        bcf_unpack(vcfRecord, BCF_UN_STR);
        bcf_get_genotypes(vcfHeader, vcfRecord, &genotypes, &capacity);

        // Derive multisets for each variant allele
        vector<vector<int>> multisets; for (int allele = 1; allele <= numVariantAlleles; allele++) { multisets.push_back({}); }
        for (int haplotype = 0; haplotype < n; haplotype++) {
            if (bcf_gt_is_missing(genotypes[haplotype])) { continue; }
            int allele = bcf_gt_allele(genotypes[haplotype]);
            if (allele == 0) { continue; }
            multisets[allele - 1].push_back(haplotype);
        }

        // Record each multiset into Treeline...
        for (const vector<int>& multiset : multisets) {
            numMultisetElements += multiset.size();
            tl.recordMultiset(curMultisetID, multiset, rankFunction);
            if (curMultisetID < k) { curMultisetID++; continue; }

            // Removing and writing out the multiset k ago if possible
            MultisetID removedMultisetID = curMultisetID - k; auto [removedNode, removedNodeChildren] = tl.removeMultiset(removedMultisetID);
            numTlNodes += removedNodeChildren.size(); for (const auto& [node, nodeChildren] : removedNodeChildren) { numTlEdges += nodeChildren.size(); }
            outMappingStream << to_string(removedNode) << "\n"; for (const auto& [node, nodeChildren] : removedNodeChildren) { outChildrenStream << to_string(node) << "," << stringVector(nodeChildren) << "\n"; }

            // Record logging information
            if (curMultisetID % bufferSize == 0) { 
                auto endTime = chrono::steady_clock::now(); auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
                logRecordStream << elapsedTime << "\t" << curMultisetID << "\t" << numTlNodes << "\t" << numTlEdges << "\t" << numMultisetElements << 
                "\t" << static_cast<double>(100.0 * numTlEdges / numMultisetElements) << "%" << endl; }
            curMultisetID++;
        }}
    
    // Remove and document the last k multisets
    for (MultisetID removedMultisetID = max(0, curMultisetID - k); removedMultisetID < curMultisetID; removedMultisetID++) {
        auto [removedNode, removedNodeChildren] = tl.removeMultiset(removedMultisetID);
        numTlNodes += removedNodeChildren.size(); for (const auto& [node, nodeChildren] : removedNodeChildren) { numTlEdges += nodeChildren.size(); }
        outMappingStream << to_string(removedNode) << "\n"; for (const auto& [node, nodeChildren] : removedNodeChildren) { outChildrenStream << to_string(node) << "," << stringVector(nodeChildren) << "\n"; }}

    // Record all final logging and return
    auto endTime = chrono::steady_clock::now(); auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
    logRecordStream << elapsedTime << "\t" << (curMultisetID) << "\t" << numTlNodes << "\t" << numTlEdges << "\t" << numMultisetElements << 
    "\t" << static_cast<double>(100.0 * numTlEdges / numMultisetElements) << "%" << endl;
    logRecordStream << "*** RUN COMPLETED ***" << endl;
    return;    

}
