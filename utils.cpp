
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

// Import Treeline
#include "Treeline.cpp"

// Rename types for readability
using LineData = pair<int, vector<int>>;
using IOMap = map<string, string>;

// A function to read the next set of lines from an input stream into a line data vector,
// optionally partitioning the first value, filtering to values below a limit, and returning whether the file limit has been reached
bool readLines(istream& inStream, vector<LineData>& linesData, int length, int maxVal = -1, bool partitionFirst = false) {
    linesData.clear(); linesData.reserve(length);
    string line; int curLength = 0;
    while (curLength < length) {
        if (!getline(inStream, line)) { return false; }
        LineData data; stringstream ss(line); string token; bool firstToken = partitionFirst;
        while (getline(ss, token, ',')) {
            if (token.empty()) { continue; } int value = stoi(token); 
            if (maxVal == -1 || value < maxVal) {
                if (firstToken) { data.first = value; firstToken = false; } 
                else { data.second.push_back(value); }}}
        linesData.emplace_back(move(data)); curLength++;
    } return true;
}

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
void encode(const IOMap& ioMap, int n = -1, int m = -1, int k = 300, int alpha = 40, int bufferSize = 1000) {

    // Set up all io streams and buffers
    ifstream inMultisetStream(ioMap.at("in-multisets")); if (!inMultisetStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-multisets")); }
    ofstream logRecordStream(ioMap.at("log-record")); if (!logRecordStream) { throw runtime_error("Unable to open log file: " + ioMap.at("log-record")); }
    ofstream outMappingStream(ioMap.at("out-mappings")); if (!outMappingStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-mappings")); }
    ofstream outGraphStream(ioMap.at("out-graph")); if (!outGraphStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-graph")); }
    string outMappingBuffer; string outGraphBuffer; vector<LineData> linesData;

    // Read the first line of the input multiset file, determining n and m if not provided
    readLines(inMultisetStream, linesData, 1); if (n == -1) { n = linesData[0].second[0]; } if (m == -1) { m = linesData[0].second[1]; }
    outMappingStream << m << "\n"; outGraphStream << n << "\n";

    // Set up Treeline, the rank function, and logging
    Treeline tl(n); int numTlNodes = n; int numTlEdges = 0; int numMultisetElements = 0; auto startTime = chrono::steady_clock::now(); 
    function<int(int overlap, int multisetSize, MultisetID recMultisetID, MultisetID curMultisetID)> rankFunction = buildRankFunction(k, alpha);
    logRecordStream << "ENCODING SUBSETS WITH PARAMETERS: \n\tin-multisets = " << ioMap.at("in-multisets") << ",\n\tlog-record = " << ioMap.at("log-record") << "\n";
    logRecordStream << "\tout-mappings = " << ioMap.at("out-mappings") << ",\n\tout-graph = " << ioMap.at("out-graph") << "\n";
    logRecordStream << "\tn = " << n << ", m = " << m << ", \n\tk = " << k << ", alpha = " << alpha << "\n\n";
    logRecordStream << "*** STARTING RUN ***\n";
    logRecordStream << "milliseconds \t multisetid \t nodes \t edges \t unencodedsize \t compression" << endl;

    // Encode the first k multisets
    for (MultisetID multisetID = 0; multisetID < min(k, m); multisetID++) { 
        if (multisetID % bufferSize == 0) { readLines(inMultisetStream, linesData, bufferSize, n); }
        const vector<int>& multiset = linesData[multisetID % bufferSize].second; numMultisetElements += multiset.size();
        tl.recordMultiset(multisetID, multiset, rankFunction); 
    
        // Push all output and logging information
        if (multisetID % bufferSize == 0) { 
            auto endTime = chrono::steady_clock::now(); auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
            logRecordStream << elapsedTime << "\t" << multisetID << "\t" << numTlNodes << "\t" << numTlEdges << "\t" << numMultisetElements << 
            "\t" << static_cast<double>(100.0 * numTlEdges / numMultisetElements) << "%" << endl;
            outMappingStream << outMappingBuffer; outMappingBuffer.clear(); outGraphStream << outGraphBuffer; outGraphBuffer.clear(); }}

    // Encode the remaining multisets...
    for (MultisetID multisetID = k; multisetID < m; multisetID++) {
        if (multisetID % bufferSize == 0) { readLines(inMultisetStream, linesData, bufferSize, n); }
        const vector<int>& multiset = linesData[multisetID % bufferSize].second; numMultisetElements += multiset.size();
        tl.recordMultiset(multisetID, multiset, rankFunction);

        // ...Additionally removing and documenting multisets now outside of the k window
        MultisetID removedMultisetID = multisetID - k; auto [removedNode, removedNodeChildren] = tl.removeMultiset(removedMultisetID);
        numTlNodes += removedNodeChildren.size(); for (const auto& [node, nodeChildren] : removedNodeChildren) { numTlEdges += nodeChildren.size(); }
        outMappingBuffer += to_string(removedNode) + "\n"; for (const auto& [node, nodeChildren] : removedNodeChildren) { outGraphBuffer += to_string(node) + "," + stringVector(nodeChildren) + "\n"; }

        // Push all output and logging information
        if (multisetID % bufferSize == 0) { 
            auto endTime = chrono::steady_clock::now(); auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
            logRecordStream << elapsedTime << "\t" << multisetID << "\t" << numTlNodes << "\t" << numTlEdges << "\t" << numMultisetElements << 
            "\t" << static_cast<double>(100.0 * numTlEdges / numMultisetElements) << "%" << endl;
            outMappingStream << outMappingBuffer; outMappingBuffer.clear(); outGraphStream << outGraphBuffer; outGraphBuffer.clear(); }}

    // Remove and document the last k multisets
    for (MultisetID removedMultisetID = max(0, m - k); removedMultisetID < m; removedMultisetID++) {
        auto [removedNode, removedNodeChildren] = tl.removeMultiset(removedMultisetID);
        numTlNodes += removedNodeChildren.size(); for (const auto& [node, nodeChildren] : removedNodeChildren) { numTlEdges += nodeChildren.size(); }
        outMappingBuffer += to_string(removedNode) + "\n"; for (const auto& [node, nodeChildren] : removedNodeChildren) { outGraphBuffer += to_string(node) + "," + stringVector(nodeChildren) + "\n"; }}

    // Push all output and logging information before returning
    auto endTime = chrono::steady_clock::now(); auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
    logRecordStream << elapsedTime << "\t" << (m - 1) << "\t" << numTlNodes << "\t" << numTlEdges << "\t" << numMultisetElements << 
    "\t" << static_cast<double>(100.0 * numTlEdges / numMultisetElements) << "%" << endl;
    logRecordStream << "*** RUN COMPLETED ***" << endl;
    outMappingStream << outMappingBuffer; outMappingBuffer.clear(); outGraphStream << outGraphBuffer; outGraphBuffer.clear();
    return;
}

// The function to span Treeline's interface with IO, fully verifying input-formatted Treeline DAG against 
// input-formatted multisets given IO locations and a logging / reading buffer size
void verify(const IOMap& ioMap, int bufferSize = 1000) {

    // Set up all io streams and buffers
    ifstream inMultisetStream(ioMap.at("in-multisets")); if (!inMultisetStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-multisets")); }
    ifstream inMappingStream(ioMap.at("in-mappings")); if (!inMappingStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-mappings")); }
    ifstream inGraphStream(ioMap.at("in-graph")); if (!inGraphStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-graph")); }
    ofstream logRecordStream(ioMap.at("log-record")); if (!logRecordStream) { throw runtime_error("Unable to open log file: " + ioMap.at("log-record")); }
    vector<LineData> linesData; 

    // Determine the sizes of encoded data n and m from the graph and mapping files
    readLines(inGraphStream, linesData, 1); int n = linesData[0].second[0];
    readLines(inMappingStream, linesData, 1); int m = linesData[0].second[0];

    // Set up Treeline and logging
    auto startTime = chrono::steady_clock::now(); 
    logRecordStream << "VERIFYING TREELINE WITH PARAMETERS: \ntin-multisets = " << ioMap.at("in-multisets") << ",\n\tin-mappings = " << ioMap.at("in-mappings") << ",\n\tin-graph = " << ioMap.at("in-graph") << "\n";
    logRecordStream << "\tlog-record = " << ioMap.at("log-record") << "\n\tn = " << n << ", m = " << m << "\n\n";
    logRecordStream << "*** STARTING RUN ***\n";
    logRecordStream << "milliseconds \t message" << endl;

    // Reconstitute the Treeline from the mapping and graph files
    auto endTime = chrono::steady_clock::now(); auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
    logRecordStream << elapsedTime << "\t" << "RECONSTITUING TREELINE..." << endl;
    Treeline tl(n); int numNodes = n;

    // Read the graph file in batches
    while (true) {
        endTime = chrono::steady_clock::now(); auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
        logRecordStream << elapsedTime << "\t" << "Reconstituted " << numNodes << " nodes..." << endl;
        bool fileContinues = readLines(inGraphStream, linesData, bufferSize, -1, true);
        numNodes += linesData.size(); for (const auto& [node, nodeChildren] : linesData) { tl.addNode(node, nodeChildren); }
        if (!fileContinues) { 
            endTime = chrono::steady_clock::now(); elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
            logRecordStream << elapsedTime << "\t" << "Reconstituted " << numNodes << " nodes." << endl; break; }}

    // Read the multiset mapping file in batches
    for (MultisetID multisetID = 0; multisetID < m; multisetID++) { 
        if (multisetID % bufferSize == 0) { 
            endTime = chrono::steady_clock::now(); elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
            logRecordStream << elapsedTime << "\t" << "Reconstituted " << multisetID << " multiset mappings..." << endl;
            readLines(inMappingStream, linesData, bufferSize); }
        NodeID multisetNode = linesData[multisetID % bufferSize].second[0]; tl.multisetMapping[multisetID] = multisetNode; }
    endTime = chrono::steady_clock::now(); elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
    logRecordStream << elapsedTime << "\t" << "Reconstituted " << m << " multiset mappings." << endl;
    logRecordStream << elapsedTime << "\t" << "RECONSTITUTION COMPLETE; VERIFYING..." << endl;

    // Verify the Treeline's encoded multisets against the input multisets in batches
    int numMultisetsVerified = 0; readLines(inMultisetStream, linesData, 1);
    while (true) {
        int endMultisetID = min(numMultisetsVerified + bufferSize, m);
        vector<MultisetID> requestedMultisetIDs; requestedMultisetIDs.reserve(bufferSize);
        for (MultisetID requestedMultisetID = numMultisetsVerified; requestedMultisetID < endMultisetID; requestedMultisetID++) { requestedMultisetIDs.push_back(requestedMultisetID); }
        map<MultisetID, vector<int>> requestedMultisets = tl.getMultisets(requestedMultisetIDs);
        readLines(inMultisetStream, linesData, bufferSize, n);
        for (MultisetID requestedMultisetID = numMultisetsVerified; requestedMultisetID < endMultisetID; requestedMultisetID++) {
            const vector<int>& inputMultiset = linesData[requestedMultisetID % bufferSize].second; const vector<int>& requestedMultiset = requestedMultisets.at(requestedMultisetID);
            vector<int> sortedInputMultiset = inputMultiset; sort(sortedInputMultiset.begin(), sortedInputMultiset.end());
            vector<int> sortedRequestedMultiset = requestedMultiset; sort(sortedRequestedMultiset.begin(), sortedRequestedMultiset.end());
            bool multisetVerified = (sortedInputMultiset.size() == sortedRequestedMultiset.size()) && (sortedInputMultiset == sortedRequestedMultiset);
            if (!multisetVerified) {
                endTime = chrono::steady_clock::now(); elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
                logRecordStream << elapsedTime << "\t" << "ERROR FOUND ON SUBSET " << requestedMultisetID << "\n" << endl;
                logRecordStream << "Input multiset: (" << inputMultiset.size() << " / {" << stringVector(inputMultiset) << "})\n";
                logRecordStream << "Multiset upon request from Treeline: (" << requestedMultiset.size() << " / {" << stringVector(requestedMultiset) << "})\n";
                logRecordStream << "*** ENDING RUN ON FAILURE ***\n";
                return; }          
        } 
        numMultisetsVerified = endMultisetID;
        endTime = chrono::steady_clock::now(); elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
        logRecordStream << elapsedTime << "\t" << "Multiset 0 to " << numMultisetsVerified << " verified." << endl;  
        if (numMultisetsVerified == m) { logRecordStream << elapsedTime << "\t" << "ALL SUBSETS VERIFIED; ENCODING VERIFIED." << endl; break; }}
    logRecordStream << "*** ENDING RUN ***\n";
}