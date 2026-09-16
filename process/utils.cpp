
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
using Pointer = long long;

// A function to create a simple string representation of any arbitrary integer vector
string stringVector(const vector<int>& intVector) {
    string result; bool first = true;
    for (int x : intVector) {
        if (!first) { result += ","; }
        result += to_string(x); first = false; }
    return result;
}

// A helper function to write an integer to a binary output
void writeBinaryInt(ostream& outStream, int value) {
    outStream.write(reinterpret_cast<const char*>(&value), sizeof(int));
}

// A helper function to write a pointer to a binary output
void writeBinaryPointer(ostream& outStream, Pointer value) {
    outStream.write(reinterpret_cast<const char*>(&value), sizeof(Pointer));
}

// A helper function to write a vector of integers to a binary output
void writeBinaryIntVector(ostream& outStream, const vector<int>& values) {        
    outStream.write(reinterpret_cast<const char*>(values.data()), values.size() * sizeof(int));
}

// A helper function to write a vector of pointers to a binary output
void writeBinaryPointerVector(ostream& outStream, const vector<Pointer>& values) {        
    outStream.write(reinterpret_cast<const char*>(values.data()), values.size() * sizeof(Pointer));
}

// A helper function to log a millisecond-specific message 
void logTimedMessage(ostream& outStream, const auto& startTime, const string& message) {
    auto endTime = chrono::steady_clock::now();
    auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
    outStream << elapsedTime << "\t" << message << endl;
}

// A function to build a rank function from (k, 0 <= alpha <= 100) where, given a node's multiset overlap and recent  
// multiset ID with relative scalings (multiset size and k), returns an alpha-weighted rank of overlap and recency of use
function<long long(int, int, MultisetID, MultisetID)> buildRankFunction(int k, int alpha) {
    return [k, alpha](int overlap, int multisetSize, MultisetID recMultisetID, MultisetID curMultisetID) -> long long {
        return 
            alpha           * static_cast<long long>(overlap) * k + 
            (100 - alpha)   * static_cast<long long>(k - (curMultisetID - recMultisetID)) * multisetSize; 
    };
}

// The function to read in a VCF and convert it to relatively lightweight Treeline input binaries
// for the most runtime-efficient encoding downstream
void inconvert(const IOMap& ioMap, string region = ".", bool unphased = false, float rareFreqHomWrite = -1.0, int bufferSize = 1000) {
    
    // Start time and set up and configure input VCF reader 
    auto startTime = chrono::steady_clock::now(); bcf_srs_t* vcfReader = bcf_sr_init();
    if (!vcfReader) { throw std::runtime_error("Could not allocate HTSlib VCF reader"); }
    if (bcf_sr_set_opt(vcfReader, BCF_SR_REQUIRE_IDX) != 0) { throw runtime_error("Failed to configure reader to require an index"); }
    if (region != "." && bcf_sr_set_regions(vcfReader, region.c_str(), 0) != 0) { throw runtime_error("Failed to set region for VCF reader: " + region + " (e.g., \"chr1:0-2000000\")"); }
    if (bcf_sr_add_reader(vcfReader, ioMap.at("in-vcf").c_str()) != 1) { throw runtime_error("Failed to add VCF reader for file: " + ioMap.at("in-vcf")); }

    // Set up all log and output streams
    ofstream logStream(ioMap.at("log")); if (!logStream) { throw runtime_error("Unable to open log file: " + ioMap.at("log")); }
    ofstream outCarriersStream(ioMap.at("out-carriers"), ios::binary); if (!outCarriersStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-carriers")); }
    ofstream outMetadataStream(ioMap.at("out-metadata"), ios::binary); if (!outMetadataStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-metadata")); }
    ofstream outPointersStream(ioMap.at("out-pointers"), ios::binary); if (!outPointersStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-pointers")); }

    // Read the VCF header, get the number of carriers, and write out to metadata
    bcf_hdr_t* vcfHeader = bcf_sr_get_header(vcfReader, 0);
    if (!vcfHeader) { bcf_sr_destroy(vcfReader); throw runtime_error("Could not read VCF header."); }
    const int numIndividuals = bcf_hdr_nsamples(vcfHeader);
    const int n = numIndividuals * (unphased ? 1 : 2);
    outMetadataStream << n << " CARRIERS\n";
    for (int individual = 0; individual < numIndividuals; individual++) { 
        string individualID = vcfHeader->samples[individual];
        if (!unphased) {
            outMetadataStream << individualID << " 1\n"; 
            outMetadataStream << individualID << " 2\n"; }
        else { outMetadataStream << individualID << "\n"; }}
    outMetadataStream << "\nVARIANTS (CHR\tPOS\tREF\tALT):\n";

    // Start logging file
    logStream << "INCONVERTING VCF WITH PARAMETERS:"
              << "\n\tin-vcf = " << ioMap.at("in-vcf")
              << "\n\tlog = " << ioMap.at("log")
              << "\n\tout-carriers = " << ioMap.at("out-carriers") 
              << "\n\tout-metadata = " << ioMap.at("out-metadata") 
              << "\n\tout-pointers = " << ioMap.at("out-pointers")
              << "\n\tregion = \"" << region << "\""
              << "\n\tunphased = " << (unphased ? "true" : "false") 
              << "\n\trareFreqHomWrite (allele freq. under which homozygotes are recorded explicitly) = " << rareFreqHomWrite
              << "\n\tbufferSize = " << bufferSize
              << "\n\tn = " << n << " (carriers, derived from vcf)\n\n";

    logStream << "*** STARTING RUN ***"
              << "\nmilliseconds \t message" << endl;

    // Read variant records, unpacking each its variant carriers
    Pointer curPointer = 0; MultisetID curMultisetID = 0; int32_t* genotypes = nullptr; int capacity = 0;
    while (bcf_sr_next_line(vcfReader)) {
        bcf1_t* vcfRecord = bcf_sr_get_line(vcfReader, 0);
        int numVariantAlleles = vcfRecord->n_allele - 1;
        string refSeq = bcf_hdr_id2name(vcfHeader, vcfRecord->rid);
        bcf_unpack(vcfRecord, BCF_UN_STR);
        bcf_get_genotypes(vcfHeader, vcfRecord, &genotypes, &capacity);

        // Derive carrier multisets and homozygote sets for each variant allele
        vector<vector<int>> multisets; vector<vector<int>> homsets; for (int allele = 1; allele <= numVariantAlleles; allele++) { 
            multisets.push_back({}); homsets.push_back({}); }
        if (!unphased) {
            for (int individual = 0; individual < numIndividuals; individual++) {
                int haplotype1 = 2 * individual; int haplotype2 = 2 * individual + 1;
                int alleleHap1 = bcf_gt_is_missing(genotypes[haplotype1]) ? 0 : bcf_gt_allele(genotypes[haplotype1]);
                int alleleHap2 = bcf_gt_is_missing(genotypes[haplotype2]) ? 0 : bcf_gt_allele(genotypes[haplotype2]);
                if (alleleHap1 > 0) { multisets[alleleHap1 - 1].push_back(haplotype1); } if (alleleHap2 > 0) { multisets[alleleHap2 - 1].push_back(haplotype2); }
                if (alleleHap1 > 0 && alleleHap1 == alleleHap2) { homsets[alleleHap1 - 1].push_back(haplotype1); }
            }
        } else {
            for (int individual = 0; individual < numIndividuals; individual++) {
                int haplotype1 = 2 * individual; int haplotype2 = 2 * individual + 1;
                int alleleHap1 = bcf_gt_is_missing(genotypes[haplotype1]) ? 0 : bcf_gt_allele(genotypes[haplotype1]);
                int alleleHap2 = bcf_gt_is_missing(genotypes[haplotype2]) ? 0 : bcf_gt_allele(genotypes[haplotype2]);
                if (alleleHap1 > 0) { multisets[alleleHap1 - 1].push_back(individual); } if (alleleHap2 > 0) { multisets[alleleHap2 - 1].push_back(individual); }
                if (alleleHap1 > 0 && alleleHap1 == alleleHap2) { homsets[alleleHap1 - 1].push_back(individual); }
        }}

        // Write out each completed variant carrier multiset and metadata, logging progress if required
        for (int allele = 1; allele <= numVariantAlleles; allele++) { 
            int numCarriers = multisets[allele - 1].size();
            writeBinaryIntVector(outCarriersStream, multisets[allele - 1]);
            writeBinaryPointer(outPointersStream, curPointer); curPointer += numCarriers;
            outMetadataStream << refSeq << "\t" << vcfRecord->pos << "\t" << vcfRecord->d.allele[0] << "\t" << vcfRecord->d.allele[allele] << "\n";
            
            // Log information
            if (curMultisetID % bufferSize == 0) {
                string message = "Inconverted " + to_string(curMultisetID) + " multisets (" + refSeq + ":" + to_string(vcfRecord->pos) + ").";
                logTimedMessage(logStream, startTime, message); }
            curMultisetID++;

            // Write out homozygotes and metadata if the allele is sufficiently rare
            if (static_cast<float>(numCarriers) / (2 * numIndividuals) < rareFreqHomWrite) {
                int numHomozygotes = homsets[allele - 1].size();
                writeBinaryIntVector(outCarriersStream, homsets[allele - 1]);
                writeBinaryPointer(outPointersStream, curPointer); curPointer += numHomozygotes; 
                outMetadataStream << refSeq << "\t" << vcfRecord->pos << "\t" << vcfRecord->d.allele[0] << "\t" << vcfRecord->d.allele[allele] << "\tH\n";

                // Log information
                if (curMultisetID % bufferSize == 0) {
                    string message = "Inconverted " + to_string(curMultisetID) + " multisets (" + refSeq + ":" + to_string(vcfRecord->pos) + ").";
                    logTimedMessage(logStream, startTime, message); }
                curMultisetID++; }
        }
    }
    string message = "Inconverted " + to_string(curMultisetID) + " multisets.";
    logTimedMessage(logStream, startTime, message);
    writeBinaryPointer(outPointersStream, curPointer);
    logStream << "*** RUN COMPLETED ***" << endl;
}

// The function to read in a VCF and directly encoding it to Treeline output binaries and 
// associated variant metadata, bypassing inconverted representations
void incodevert(const IOMap& ioMap, string region = ".", bool unphased = false, int k = 1000, int alpha = 10, float rareFreqHomWrite = -1.0, int bufferSize = 1000) {
    
    // Start time and set up and configure input VCF reader 
    auto startTime = chrono::steady_clock::now(); bcf_srs_t* vcfReader = bcf_sr_init();
    deque<Pointer> unencodedSizeQueue;
    if (!vcfReader) { throw std::runtime_error("Could not allocate HTSlib VCF reader"); }
    if (bcf_sr_set_opt(vcfReader, BCF_SR_REQUIRE_IDX) != 0) { throw runtime_error("Failed to configure reader to require an index"); }
    if (region != "." && bcf_sr_set_regions(vcfReader, region.c_str(), 0) != 0) { throw runtime_error("Failed to set region for VCF reader: " + region + " (e.g., \"chr1:0-2000000\")"); }
    if (bcf_sr_add_reader(vcfReader, ioMap.at("in-vcf").c_str()) != 1) { throw runtime_error("Failed to add VCF reader for file: " + ioMap.at("in-vcf")); }

    // Set up all log and output streams
    ofstream logStream(ioMap.at("log")); if (!logStream) { throw runtime_error("Unable to open log file: " + ioMap.at("log")); }
    ofstream outChildrenStream(ioMap.at("out-children"), ios::binary); if (!outChildrenStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-children")); }
    ofstream outMappingStream(ioMap.at("out-mappings"), ios::binary); if (!outMappingStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-mappings")); }
    ofstream outMetadataStream(ioMap.at("out-metadata"), ios::binary); if (!outMetadataStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-metadata")); }
    ofstream outNodesStream(ioMap.at("out-nodes"), ios::binary); if (!outNodesStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-nodes")); }
    ofstream outPointersStream(ioMap.at("out-pointers"), ios::binary); if (!outPointersStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-pointers")); }
    
    // Read the VCF header, get the number of carriers, and write out to metadata
    bcf_hdr_t* vcfHeader = bcf_sr_get_header(vcfReader, 0);
    if (!vcfHeader) { bcf_sr_destroy(vcfReader); throw runtime_error("Could not read VCF header."); }
    const int numIndividuals = bcf_hdr_nsamples(vcfHeader);
    const int n = numIndividuals * (unphased ? 1 : 2);
    outMetadataStream << n << " CARRIERS\n";
    for (int individual = 0; individual < numIndividuals; individual++) { 
        string individualID = vcfHeader->samples[individual];
        if (!unphased) {
            outMetadataStream << individualID << " 1\n"; 
            outMetadataStream << individualID << " 2\n"; }
        else { outMetadataStream << individualID << "\n"; }}
    outMetadataStream << "\nVARIANTS (CHR\tPOS\tREF\tALT):\n";

    // Start Treeline, the rank function, and logging
    logStream << "INCODEVERTING VCF WITH PARAMETERS:"
              << "\n\tin-vcf = " << ioMap.at("in-vcf")
              << "\n\tlog = " << ioMap.at("log")
              << "\n\tout-children = " << ioMap.at("out-children") 
              << "\n\tout-mappings = " << ioMap.at("out-mappings")
              << "\n\tout-metadata = " << ioMap.at("out-metadata") 
              << "\n\tout-nodes = " << ioMap.at("out-nodes") 
              << "\n\tout-pointers = " << ioMap.at("out-pointers") 
              << "\n\tregion = \"" << region << "\""
              << "\n\tunphased = " << (unphased ? "true" : "false") 
              << "\n\tk = " << k 
              << "\n\talpha = " << alpha 
              << "\n\trareFreqHomWrite (allele freq. under which homozygotes are recorded explicitly) = " << rareFreqHomWrite
              << "\n\tbufferSize = " << bufferSize
              << "\n\tn = " << n << " (carriers, derived from vcf)\n\n";
    logStream << "*** STARTING RUN ***"
              << "\nmilliseconds \t multisetid \t nodes \t edges \t unencodedsize \t compression \t message" << endl;
    Treeline tl(n); int numTlNodes = n; Pointer numTlEdges = 0; Pointer numMultisetElements = 0;
    function<long long(int overlap, int multisetSize, MultisetID recMultisetID, MultisetID curMultisetID)> rankFunction = buildRankFunction(k, alpha);

    // Read variant records, unpacking each its variant carriers
    MultisetID curMultisetID = 0; Pointer curOutPointer = 0; int32_t* genotypes = nullptr; int capacity = 0;
    while (bcf_sr_next_line(vcfReader)) {
        bcf1_t* vcfRecord = bcf_sr_get_line(vcfReader, 0);
        int numVariantAlleles = vcfRecord->n_allele - 1;
        string refSeq = bcf_hdr_id2name(vcfHeader, vcfRecord->rid);
        bcf_unpack(vcfRecord, BCF_UN_STR);
        bcf_get_genotypes(vcfHeader, vcfRecord, &genotypes, &capacity);

        // Derive carrier multisets and homozygote sets for each variant allele
        vector<vector<int>> multisets; vector<vector<int>> homsets; for (int allele = 1; allele <= numVariantAlleles; allele++) { 
            multisets.push_back({}); homsets.push_back({}); }
        if (!unphased) {
            for (int individual = 0; individual < numIndividuals; individual++) {
                int haplotype1 = 2 * individual; int haplotype2 = 2 * individual + 1;
                int alleleHap1 = bcf_gt_is_missing(genotypes[haplotype1]) ? 0 : bcf_gt_allele(genotypes[haplotype1]);
                int alleleHap2 = bcf_gt_is_missing(genotypes[haplotype2]) ? 0 : bcf_gt_allele(genotypes[haplotype2]);
                if (alleleHap1 > 0) { multisets[alleleHap1 - 1].push_back(haplotype1); } if (alleleHap2 > 0) { multisets[alleleHap2 - 1].push_back(haplotype2); }
                if (alleleHap1 > 0 && alleleHap1 == alleleHap2) { homsets[alleleHap1 - 1].push_back(haplotype1); }
            }
        } else {
            for (int individual = 0; individual < numIndividuals; individual++) {
                int haplotype1 = 2 * individual; int haplotype2 = 2 * individual + 1;
                int alleleHap1 = bcf_gt_is_missing(genotypes[haplotype1]) ? 0 : bcf_gt_allele(genotypes[haplotype1]);
                int alleleHap2 = bcf_gt_is_missing(genotypes[haplotype2]) ? 0 : bcf_gt_allele(genotypes[haplotype2]);
                if (alleleHap1 > 0) { multisets[alleleHap1 - 1].push_back(individual); } if (alleleHap2 > 0) { multisets[alleleHap2 - 1].push_back(individual); }
                if (alleleHap1 > 0 && alleleHap1 == alleleHap2) { homsets[alleleHap1 - 1].push_back(individual); }
        }}

        // Determine all multisets to encode, including homozygote sets if sufficeintly rare, and write out metadata
        vector<string> positionMetadata;
        for (int allele = 1; allele <= numVariantAlleles; allele++) {
            positionMetadata.push_back(refSeq + "\t" + to_string(vcfRecord->pos) + "\t" + vcfRecord->d.allele[0] + "\t" + vcfRecord->d.allele[allele] + "\n");
            int numCarriers = multisets[allele - 1].size();
            if (static_cast<float>(numCarriers) / (2 * numIndividuals) < rareFreqHomWrite) {
                multisets.push_back(move(homsets[allele - 1]));
                positionMetadata.push_back(refSeq + "\t" + to_string(vcfRecord->pos) + "\t" + vcfRecord->d.allele[0] + "\t" + vcfRecord->d.allele[allele] + "\tH\n"); }}
        for (const string& metadataLine : positionMetadata) { outMetadataStream << metadataLine; }

        // Encode each multiset into the Treeline...
        for (const vector<int>& multiset : multisets) {
            numMultisetElements += multiset.size(); if (curMultisetID % bufferSize == 0 && curMultisetID > 0) { unencodedSizeQueue.push_back(numMultisetElements); }
            tl.recordMultiset(curMultisetID, multiset, rankFunction);
            if (curMultisetID < k) { curMultisetID++; continue; }

            // ...Removing and writing out the multiset k ago if possible
            MultisetID removedMultisetID = curMultisetID - k; auto [removedNode, removedNodeChildren] = tl.removeMultiset(removedMultisetID);
            numTlNodes += removedNodeChildren.size(); for (const auto& [node, nodeChildren] : removedNodeChildren) { numTlEdges += nodeChildren.size(); }
            writeBinaryInt(outMappingStream, removedNode);
            for (const auto& [node, nodeChildren] : removedNodeChildren) {
                writeBinaryInt(outNodesStream, node);
                writeBinaryIntVector(outChildrenStream, nodeChildren);
                writeBinaryPointer(outPointersStream, curOutPointer); curOutPointer += nodeChildren.size(); }

            // Record logging information
            if (removedMultisetID % bufferSize == 0 && removedMultisetID > 0) {
                Pointer unencodedSize = unencodedSizeQueue.front(); unencodedSizeQueue.pop_front();
                string message = to_string(removedMultisetID) + "\t" + to_string(numTlNodes) + "\t" + to_string(numTlEdges) + "\t" + to_string(unencodedSize);
                message += "\t" + to_string(static_cast<double>(100.0 * numTlEdges / unencodedSize)) + "%\t Currently encoding at " + refSeq + ":" + to_string(vcfRecord->pos) + ".";
                logTimedMessage(logStream, startTime, message); }
            curMultisetID++;
        }}

    // Remove and document the last k multisets
    for (MultisetID removedMultisetID = max(0, curMultisetID - k); removedMultisetID < curMultisetID; removedMultisetID++) {
        auto [removedNode, removedNodeChildren] = tl.removeMultiset(removedMultisetID);
        numTlNodes += removedNodeChildren.size(); for (const auto& [node, nodeChildren] : removedNodeChildren) { numTlEdges += nodeChildren.size(); }
        writeBinaryInt(outMappingStream, removedNode);
        for (const auto& [node, nodeChildren] : removedNodeChildren) {
            writeBinaryInt(outNodesStream, node);
            writeBinaryIntVector(outChildrenStream, nodeChildren);
            writeBinaryPointer(outPointersStream, curOutPointer); curOutPointer += nodeChildren.size(); }

        // Record logging information
        if (removedMultisetID % bufferSize == 0) {
            Pointer unencodedSize = unencodedSizeQueue.front(); unencodedSizeQueue.pop_front();
            string message = to_string(removedMultisetID) + "\t" + to_string(numTlNodes) + "\t" + to_string(numTlEdges) + "\t" + to_string(unencodedSize);
            message += "\t" + to_string(static_cast<double>(100.0 * numTlEdges / unencodedSize)) + "%\t Removing last k multisets.";
            logTimedMessage(logStream, startTime, message); }
    }

    // Detail all trivial leaf children pointers and IDs
    writeBinaryPointerVector(outPointersStream, vector<Pointer>(n + 1, curOutPointer));
    vector<int> leafIDs; leafIDs.reserve(n); for (int i = 0; i < n; i++) { leafIDs.push_back(i); }
    writeBinaryIntVector(outNodesStream, leafIDs);

    // Record all final logging and return
    string message = to_string(curMultisetID) + "\t" + to_string(numTlNodes) + "\t" + to_string(numTlEdges) + "\t" + to_string(numMultisetElements);
    message += "\t" + to_string(static_cast<double>(100.0 * numTlEdges / numMultisetElements)) + "%\t Complete.";
    logTimedMessage(logStream, startTime, message);
    logStream << "*** RUN COMPLETED ***" << endl;
    return;
}

// The function to span Treeline's interface with IO, fully encode input-formatted multisets into an output-formatted Treeline DAG
// given IO locations, a logging / reading buffer size, n, m, k, and alpha
void encode(const IOMap& ioMap, int k = 1000, int alpha = 10, int bufferSize = 1000) {

    // Set up all timing, input, log, and output streams
    auto startTime = chrono::steady_clock::now(); 
    deque<Pointer> unencodedSizeQueue;
    ifstream inCarriersStream(ioMap.at("in-carriers"), ios::binary); if (!inCarriersStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-carriers")); }
    ifstream inMetadata(ioMap.at("in-metadata")); if (!inMetadata) { throw runtime_error("Unable to open input file: " + ioMap.at("in-metadata")); }
    ifstream inPointersStream(ioMap.at("in-pointers"), ios::binary | ios::ate); if (!inPointersStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-pointers")); }
    ofstream logStream(ioMap.at("log")); if (!logStream) { throw runtime_error("Unable to open log file: " + ioMap.at("log")); }
    ofstream outChildrenStream(ioMap.at("out-children"), ios::binary); if (!outChildrenStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-children")); }
    ofstream outMappingStream(ioMap.at("out-mappings"), ios::binary); if (!outMappingStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-mappings")); }
    ofstream outNodesStream(ioMap.at("out-nodes"), ios::binary); if (!outNodesStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-nodes")); }
    ofstream outPointersStream(ioMap.at("out-pointers"), ios::binary); if (!outPointersStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-pointers")); }
    
    // Set up Treeline, the rank function, and logging
    int n; inMetadata >> n; int m = (inPointersStream.tellg() / sizeof(Pointer)) - 1; inPointersStream.seekg(0, ios::beg);
    logStream << "ENCODING MULTISETS WITH PARAMETERS:"
              << "\n\tin-carriers = " << ioMap.at("in-carriers") 
              << "\n\tin-metadata = " << ioMap.at("in-metadata") 
              << "\n\tin-pointers = " << ioMap.at("in-pointers")
              << "\n\tlog = " << ioMap.at("log")
              << "\n\tout-children = " << ioMap.at("out-children") 
              << "\n\tout-mappings = " << ioMap.at("out-mappings")
              << "\n\tout-nodes = " << ioMap.at("out-nodes") 
              << "\n\tout-pointers = " << ioMap.at("out-pointers") 
              << "\n\tn = " << n << " (carriers, derived from metadata)"
              << "\n\tm = " << m << " (multisets, derived from pointers)"
              << "\n\tk = " << k 
              << "\n\talpha = " << alpha << "\n\n";
    logStream << "*** STARTING RUN ***"
              << "\nmilliseconds \t multisetid \t nodes \t edges \t unencodedsize \t compression" << endl;
    Treeline tl(n); int numTlNodes = n; Pointer numTlEdges = 0; Pointer numMultisetElements = 0;
    function<long long(int overlap, int multisetSize, MultisetID recMultisetID, MultisetID curMultisetID)> rankFunction = buildRankFunction(k, alpha);

    // Read buffer-sized lists of pointers
    MultisetID curMultisetID = 0; Pointer curPointer = 0; Pointer curOutPointer = 0; inPointersStream.seekg(sizeof(Pointer), ios::cur); int numMultisetsRead = -1;
    while (numMultisetsRead != 0) {
        vector<Pointer> pointersRead(bufferSize); inPointersStream.read(reinterpret_cast<char*>(pointersRead.data()), bufferSize * sizeof(Pointer));
        numMultisetsRead = inPointersStream.gcount() / sizeof(Pointer); pointersRead.resize(numMultisetsRead);

        // Read each multiset's carriers, recording each into the Treeline...
        for (Pointer nextPointer : pointersRead) {
            vector<int> multiset(nextPointer - curPointer); inCarriersStream.read(reinterpret_cast<char*>(multiset.data()), (nextPointer - curPointer) * sizeof(int)); curPointer = nextPointer;
            numMultisetElements += multiset.size(); if (curMultisetID % bufferSize == 0 && curMultisetID > 0) { unencodedSizeQueue.push_back(numMultisetElements); }
            tl.recordMultiset(curMultisetID, multiset, rankFunction);
            if (curMultisetID < k) { curMultisetID++; continue; }

            // ...Removing and writing out the multiset k ago if possible
            MultisetID removedMultisetID = curMultisetID - k; auto [removedNode, removedNodeChildren] = tl.removeMultiset(removedMultisetID);
            numTlNodes += removedNodeChildren.size(); for (const auto& [node, nodeChildren] : removedNodeChildren) { numTlEdges += nodeChildren.size(); }
            writeBinaryInt(outMappingStream, removedNode);
            for (const auto& [node, nodeChildren] : removedNodeChildren) {
                writeBinaryInt(outNodesStream, node);
                writeBinaryIntVector(outChildrenStream, nodeChildren);
                writeBinaryPointer(outPointersStream, curOutPointer); curOutPointer += nodeChildren.size(); }

            // Record logging information
            if (removedMultisetID % bufferSize == 0 && removedMultisetID > 0) {
                Pointer unencodedSize = unencodedSizeQueue.front(); unencodedSizeQueue.pop_front();
                string message = to_string(removedMultisetID) + "\t" + to_string(numTlNodes) + "\t" + to_string(numTlEdges) + "\t" + to_string(unencodedSize);
                message += "\t" + to_string(static_cast<double>(100.0 * numTlEdges / unencodedSize)) + "%";
                logTimedMessage(logStream, startTime, message); }
            curMultisetID++;    
        }}

    // Remove and document the last k multisets
    for (MultisetID removedMultisetID = max(0, curMultisetID - k); removedMultisetID < curMultisetID; removedMultisetID++) {
        auto [removedNode, removedNodeChildren] = tl.removeMultiset(removedMultisetID);
        numTlNodes += removedNodeChildren.size(); for (const auto& [node, nodeChildren] : removedNodeChildren) { numTlEdges += nodeChildren.size(); }
        writeBinaryInt(outMappingStream, removedNode);
        for (const auto& [node, nodeChildren] : removedNodeChildren) {
            writeBinaryInt(outNodesStream, node);
            writeBinaryIntVector(outChildrenStream, nodeChildren);
            writeBinaryPointer(outPointersStream, curOutPointer); curOutPointer += nodeChildren.size(); }

        // Record logging information
        if (removedMultisetID % bufferSize == 0) {
            Pointer unencodedSize = unencodedSizeQueue.front(); unencodedSizeQueue.pop_front();
            string message = to_string(removedMultisetID) + "\t" + to_string(numTlNodes) + "\t" + to_string(numTlEdges) + "\t" + to_string(unencodedSize);
            message += "\t" + to_string(static_cast<double>(100.0 * numTlEdges / unencodedSize)) + "%";
            logTimedMessage(logStream, startTime, message); }}

    // Detail all trivial leaf children pointers and IDs
    writeBinaryPointerVector(outPointersStream, vector<Pointer>(n + 1, curOutPointer));
    vector<int> leafIDs; leafIDs.reserve(n); for (int i = 0; i < n; i++) { leafIDs.push_back(i); }
    writeBinaryIntVector(outNodesStream, leafIDs);

    // Record all final logging and return
    string message = to_string(curMultisetID) + "\t" + to_string(numTlNodes) + "\t" + to_string(numTlEdges) + "\t" + to_string(numMultisetElements);
    message += "\t" + to_string(static_cast<double>(100.0 * numTlEdges / numMultisetElements)) + "%";
    logTimedMessage(logStream, startTime, message);
    logStream << "*** RUN COMPLETED ***" << endl;
    return;
}

// The function to scan a set of Treeline output files, detect nodes of various indegrees / outdegrees, and eliminate them to new Treeline outputs
void reduce(const IOMap& ioMap, const unordered_set<string>& eliminateDegrees = {"2x2"}, int bufferSize = 1000) {

    // Set up all timing, input, log, and output streams
    auto startTime = chrono::steady_clock::now(); 
    ifstream inChildrenStream(ioMap.at("in-children"), ios::binary); if (!inChildrenStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-children")); }
    ifstream inMappingStream(ioMap.at("in-mappings"), ios::binary | ios::ate); if (!inMappingStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-mappings")); }
    ifstream inNodesStream(ioMap.at("in-nodes"), ios::binary); if (!inNodesStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-nodes")); }
    ifstream inPointersStream(ioMap.at("in-pointers"), ios::binary); if (!inPointersStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-pointers")); }
    ofstream logStream(ioMap.at("log")); if (!logStream) { throw runtime_error("Unable to open log file: " + ioMap.at("log")); }
    ofstream outChildrenStream(ioMap.at("out-children"), ios::binary); if (!outChildrenStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-children")); }
    ofstream outMappingStream(ioMap.at("out-mappings"), ios::binary); if (!outMappingStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-mappings")); }
    ofstream outNodesStream(ioMap.at("out-nodes"), ios::binary); if (!outNodesStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-nodes")); }
    ofstream outPointersStream(ioMap.at("out-pointers"), ios::binary); if (!outPointersStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-pointers")); }

    // Start logging
    int n; inNodesStream.read(reinterpret_cast<char*>(&n), sizeof(int)); inNodesStream.seekg(0, ios::beg);
    int m = inMappingStream.tellg() / sizeof(int); inMappingStream.seekg(0, ios::beg);
    logStream << "REDUCING TREELINE OUTPUT WITH PARAMETERS:"
              << "\n\tin-children = " << ioMap.at("in-children") 
              << "\n\tin-mappings = " << ioMap.at("in-mappings")
              << "\n\tin-nodes = " << ioMap.at("in-nodes") 
              << "\n\tin-pointers = " << ioMap.at("in-pointers")
              << "\n\tlog = " << ioMap.at("log")
              << "\n\tout-children = " << ioMap.at("out-children") 
              << "\n\tout-mappings = " << ioMap.at("out-mappings")
              << "\n\tout-nodes = " << ioMap.at("out-nodes") 
              << "\n\tout-pointers = " << ioMap.at("out-pointers") 
              << "\n\tn = " << n << " (carriers, derived from nodes)"
              << "\n\tm = " << m << " (multisets, derived from mapping)"
              << "\n\teliminate-degrees = "; for (const string& degree : eliminateDegrees) { logStream << degree << "\t"; }
    logStream << "\n\tbufferSize = " << bufferSize << "\n\n";
    logStream << "*** STARTING RUN ***"
              << "\nmilliseconds \t nodesread"; 
    for (const string& degree : eliminateDegrees) { logStream << "\t" << degree << "elim " << degree << "frac"; } logStream << "\tnodesout \tmessage" << endl;
    int totalNodesRead = 0; int totalNodesOut = 0; map<string, int> degreeBannedCounts;
    string message = to_string(totalNodesRead);
    for (const string& degree : eliminateDegrees) { message += "\t0\t0%"; }        
    message += "\t" + to_string(totalNodesOut) + "\tREADING/WRITING MAPPINGS NODE WHITELIST...";
    logTimedMessage(logStream, startTime, message);

    // Read SNP-mapped nodes into the whitelist and directly write out mappings
    vector<int> mappingNodes(m); inMappingStream.read(reinterpret_cast<char*>(mappingNodes.data()), m * sizeof(int));
    unordered_set<int> whiteListedNodes(mappingNodes.begin(), mappingNodes.end());
    writeBinaryIntVector(outMappingStream, mappingNodes);

    // Read buffer-sized lists of node IDs, initializing partition-specific Treelines
    Pointer curPointer = 0; Pointer curOutPointer = 0; inPointersStream.seekg(sizeof(Pointer), ios::cur); int numNodesRead = -1;
    while (numNodesRead != 0) {
        vector<int> nodesRead(bufferSize); inNodesStream.read(reinterpret_cast<char*>(nodesRead.data()), bufferSize * sizeof(int));
        numNodesRead = inNodesStream.gcount() / sizeof(int); nodesRead.resize(numNodesRead);
        if (numNodesRead == 0) { break; }
        Treeline tl = Treeline(n); vector<NodeID> savedNodes; savedNodes.reserve(numNodesRead);

        // Read all nodes' children to reconstruct a Treeline on the partition
        for (NodeID node : nodesRead) {
            Pointer nextPointer; inPointersStream.read(reinterpret_cast<char*>(&nextPointer), sizeof(Pointer));
            vector<int> nodeChildren(nextPointer - curPointer); inChildrenStream.read(reinterpret_cast<char*>(nodeChildren.data()), (nextPointer - curPointer) * sizeof(int)); curPointer = nextPointer;
            tl.connect(node, nodeChildren); }

        // Iterate over the parition's nodes in topological order, eliminating banned-degree, non-whitelisted nodes, whitelisting any nodes from future partitions whose 
        // parents would be locked in the current partition (Children of this partition's nodes that were not enumerated here (no children available))
        for (NodeID node : nodesRead) {
            vector<NodeID> nodeChildren = tl.children[node]; vector<NodeID> nodeParents = tl.parents[node];
            for(NodeID nodeChild : nodeChildren) { if (tl.children[nodeChild].size() == 0) { whiteListedNodes.insert(nodeChild); }}
            string degreeString = to_string(tl.parents[node].size()) + "x" + to_string(tl.children[node].size());

            // If we're in the whitelist, remove it: we're guranteed to never need this recording again
            bool inWhiteList = whiteListedNodes.erase(node);
            if (eliminateDegrees.contains(degreeString) && !inWhiteList) {
                degreeBannedCounts[degreeString]++; tl.disconnect(node, nodeChildren);
                for (NodeID parentID : nodeParents) { tl.disconnect(parentID, {node}); tl.connect(parentID, nodeChildren); }
                continue; }
            savedNodes.push_back(node); }
        
        // Iterate over all non-eliminated nodes and write to output
        totalNodesOut += savedNodes.size();
        for(NodeID node : savedNodes) {
            vector<NodeID> nodeChildren = tl.children[node];
            writeBinaryInt(outNodesStream, node);
            writeBinaryIntVector(outChildrenStream, nodeChildren);
            writeBinaryPointer(outPointersStream, curOutPointer); curOutPointer += nodeChildren.size(); }

        // Log all results
        totalNodesRead += numNodesRead;
        string message = to_string(totalNodesRead);
        for (const string& degree : eliminateDegrees) { message += "\t" + to_string(degreeBannedCounts[degree]) +
            "\t" + to_string(static_cast<double>(100.0 * degreeBannedCounts[degree] / totalNodesRead)) + "%" ; }        
        message += "\t" + to_string(totalNodesOut) + "\t--";
        logTimedMessage(logStream, startTime, message);
    }
    
    // Add the final pointer and complete
    writeBinaryPointer(outPointersStream, curOutPointer);
    logStream << "*** RUN COMPLETED ***" << endl;
}

// A function to verify Treeline output against carrier inputs, spanning Treeline's interface with IO 
void verify(const IOMap& ioMap, int bufferSize = 1000) {

    // Set up all timing, input and log streams
    auto startTime = chrono::steady_clock::now();
    ifstream inCarriersStream(ioMap.at("in-carriers"), ios::binary); if (!inCarriersStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-carriers")); }
    ifstream inMetadata(ioMap.at("in-metadata")); if (!inMetadata) { throw runtime_error("Unable to open input file: " + ioMap.at("in-metadata")); }
    ifstream inCarrierPointersStream(ioMap.at("in-carrier-pointers"), ios::binary | ios::ate); if (!inCarrierPointersStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-carrier-pointers")); }
    ifstream inChildrenStream(ioMap.at("in-children"), ios::binary); if (!inChildrenStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-children")); }
    ifstream inMappingStream(ioMap.at("in-mappings"), ios::binary); if (!inMappingStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-mappings")); }
    ifstream inNodesStream(ioMap.at("in-nodes"), ios::binary | ios::ate); if (!inNodesStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-nodes")); }
    ifstream inChildrenPointersStream(ioMap.at("in-children-pointers"), ios::binary); if (!inChildrenPointersStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-children-pointers")); }
    ofstream logStream(ioMap.at("log")); if (!logStream) { throw runtime_error("Unable to open log file: " + ioMap.at("log")); }

    // Set up logging and reconstitute Treeline
    int n; inMetadata >> n; int numNodes = inNodesStream.tellg() / sizeof(int); inNodesStream.seekg(0, ios::beg);
    int m = (inCarrierPointersStream.tellg() / sizeof(Pointer)) - 1; inCarrierPointersStream.seekg(0, ios::beg);
    logStream << "VERIFYING TREELINE OUTPUT AGAINST INPUT WITH PARAMETERS:"
              << "\n\tin-carriers = " << ioMap.at("in-carriers") 
              << "\n\tin-metadata = " << ioMap.at("in-metadata") 
              << "\n\tin-carrier-pointers = " << ioMap.at("in-carrier-pointers")
              << "\n\tin-children = " << ioMap.at("in-children") 
              << "\n\tin-mappings = " << ioMap.at("in-mappings") 
              << "\n\tin-nodes = " << ioMap.at("in-nodes") 
              << "\n\tin-children-pointers = " << ioMap.at("in-children-pointers")
              << "\n\tlog = " << ioMap.at("log")
              << "\n\tbufferSize = " << bufferSize
              << "\n\tn = " << n << " (carriers, derived from metadata)"
              << "\n\tnumNodes = " << numNodes << " (nodes, derived from nodes)"
              << "\n\tm = " << m << " (multisets, derived from carrier pointers)""\n\n";
    logStream << "*** STARTING RUN ***"
              << "\nmilliseconds \t message" << endl;
    Treeline tl(n);
    logTimedMessage(logStream, startTime, "RECONSTITUING TREELINE NODES...");

    // Read buffer-sized lists of node IDs, pushing children connections into the Treeline and logging
    Pointer curChildrenPointer = 0; inChildrenPointersStream.seekg(sizeof(Pointer), ios::cur); int numNodesRead = -1; int totalNodes = 0;
    while (numNodesRead != 0) {
        vector<int> nodesRead(bufferSize); inNodesStream.read(reinterpret_cast<char*>(nodesRead.data()), bufferSize * sizeof(int));
        numNodesRead = inNodesStream.gcount() / sizeof(int); nodesRead.resize(numNodesRead);
        if (numNodesRead == 0) { break; }

        // Read each node's children, reconstructing the Treeline
        for (NodeID node : nodesRead) {
            Pointer nextChildrenPointer; inChildrenPointersStream.read(reinterpret_cast<char*>(&nextChildrenPointer), sizeof(Pointer));
            vector<int> nodeChildren(nextChildrenPointer - curChildrenPointer); inChildrenStream.read(reinterpret_cast<char*>(nodeChildren.data()), (nextChildrenPointer - curChildrenPointer) * sizeof(int)); curChildrenPointer = nextChildrenPointer;
            tl.addNode(node, nodeChildren); }
        totalNodes += numNodesRead;
        logTimedMessage(logStream, startTime, "Reconstituted " + to_string(totalNodes) + " nodes."); }
    logTimedMessage(logStream, startTime, "RECONSTITUING TREELINE MULTISET MAPPINGS...");

    // Read buffer-sized lists of multiset-to-node mappings, pushing them into the Treeline, and logging
    MultisetID curMultisetID = 0; int multisetMappingsRead = -1;
    while (multisetMappingsRead != 0) {
        vector<int> mappingsRead(bufferSize); inMappingStream.read(reinterpret_cast<char*>(mappingsRead.data()), bufferSize * sizeof(int));
        multisetMappingsRead = inMappingStream.gcount() / sizeof(int); mappingsRead.resize(multisetMappingsRead);
        if (multisetMappingsRead == 0) { break; }
        for (NodeID mappedNode : mappingsRead) { tl.multisetMapping[curMultisetID] = mappedNode; curMultisetID++; }
        logTimedMessage(logStream, startTime, "Reconstituted multiset mapping 0 to " + to_string(curMultisetID - 1) + "."); }
    logTimedMessage(logStream, startTime, "TREELINE RECONSTITUTED. VERIFYING MULTISETS...");

    // Read buffer-sized lists of input carrier multisets, verifying the Treeline agaisnt each 
    Pointer curCarrierPointer = 0; inCarrierPointersStream.seekg(sizeof(Pointer), ios::cur); int numMultisetsRead = -1; curMultisetID = 0;
    while (numMultisetsRead != 0) {
        vector<Pointer> carrierPointersRead(bufferSize); inCarrierPointersStream.read(reinterpret_cast<char*>(carrierPointersRead.data()), bufferSize * sizeof(Pointer));
        numMultisetsRead = inCarrierPointersStream.gcount() / sizeof(Pointer); carrierPointersRead.resize(numMultisetsRead);
        if (numMultisetsRead == 0) { break; }

        // Record all multiset IDs and the input multisetID-to-carriers map 
        vector<MultisetID> multisetIDsToCheck; multisetIDsToCheck.reserve(numMultisetsRead); map<MultisetID, vector<int>> inputMultisets;
        for (Pointer nextCarrierPointer : carrierPointersRead) {
            vector<int> carriers(nextCarrierPointer - curCarrierPointer); 
            inCarriersStream.read(reinterpret_cast<char*>(carriers.data()), (nextCarrierPointer - curCarrierPointer) * sizeof(int)); 
            curCarrierPointer = nextCarrierPointer;
            inputMultisets[curMultisetID] = move(carriers);
            multisetIDsToCheck.push_back(curMultisetID); curMultisetID++; }

        // Derive Treeline's unencoded multisets 
        map<MultisetID, vector<int>> treelineMultisets = tl.getMultisets(multisetIDsToCheck);

        // Verify each multiset
        for (MultisetID multisetID : multisetIDsToCheck) {
            vector<int>& inputMultiset = inputMultisets[multisetID]; sort(inputMultiset.begin(), inputMultiset.end());
            vector<int>& treelineMultiset = treelineMultisets[multisetID]; sort(treelineMultiset.begin(), treelineMultiset.end());
            bool multisetVerified = (inputMultiset.size() == treelineMultiset.size()) && (inputMultiset == treelineMultiset);
            if (!multisetVerified) {
                auto endTime = chrono::steady_clock::now(); auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
                logTimedMessage(logStream, startTime, "ERROR FOUND ON SUBSET " + to_string(multisetID) + ".");
                logStream << "Input multiset: (" << inputMultiset.size() << " / {" << stringVector(inputMultiset) << "})\n";
                logStream << "Treeline-supplied multiset: (" << treelineMultiset.size() << " / {" << stringVector(treelineMultiset) << "})\n";
                logStream << "*** ENDING RUN ON FAILURE ***\n";
                return; }}
        logTimedMessage(logStream, startTime, "Multiset 0 to " + to_string(curMultisetID) + " verified.");
    }
    logTimedMessage(logStream, startTime, "ALL SUBSETS VERIFIED; ENCODING VERIFIED.");
    logStream << "*** ENDING RUN ON SUCCESS ***\n";
}