
// Import basic algorithms
#pragma once
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;

// Import Treeline
#include "Treeline.cpp"

// Rename types for readability
using LineData = pair<int, vector<int>>;
using IOMap = map<string, string>;

// A function to read the next set of lines from an input stream into a line data vector,
// optionally partitioning the first value and returning whether the file limit has been reached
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
                else { data.second.push_back(value); } }
        }
        linesData.emplace_back(move(data)); curLength++;
    } return true;
}

// A function to create a simple string representation of a subset
string stringSubset(const vector<int>& subset) {
    string result; bool first = true;
    for (int x : subset) {
        if (!first) { result += ","; }
        result += to_string(x); first = false; }
    return result;
}

// A function to build a rank function based on alpha, rho, and nu parameters with 0-value optimization
function<int(int, int, int)> buildRankFunction(int alpha, int rho, int nu) {
    if (alpha == 0 && rho == 0 && nu == 0) { return [](int, int, int) -> int { return 0; }; }
    else if (alpha == 0 && rho == 0) { return [nu](int, int, int noneCount) -> int { return nu * noneCount; }; }
    else if (alpha == 0 && nu == 0) { return [rho](int, int residualCount, int) -> int { return rho * residualCount; }; }
    else if (rho == 0 && nu == 0) { return [alpha](int nonResidualCount, int, int) -> int { return alpha * nonResidualCount; }; }
    else if (alpha == 0) { return [rho, nu](int, int residualCount, int noneCount) -> int { return rho * residualCount + nu * noneCount; }; }
    else if (rho == 0) { return [alpha, nu](int nonResidualCount, int, int noneCount) -> int { return alpha * nonResidualCount + nu * noneCount; }; }
    else if (nu == 0) { return [alpha, rho](int nonResidualCount, int residualCount, int) -> int { return alpha * nonResidualCount + rho * residualCount; }; }
    else { return [alpha, rho, nu](int nonResidualCount, int residualCount, int noneCount) -> int {
        return alpha * nonResidualCount + rho * residualCount + nu * noneCount; }; }
}

// The function to span Treeline's interface with IO, fully encode input-formatted subsets into an output-formatted Treeline DAG
// given IO locations, a logging / reading buffer size, n, m, k, alpha, rho, and nu
void encode(const IOMap& ioMap, int n = -1, int m = -1, int k = 300, int alpha = 1, int rho = 0, int nu = 0, int bufferSize = 1000) {

    // Set up all io streams and buffers
    ifstream inSubsetStream(ioMap.at("in-subsets")); if (!inSubsetStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-subsets")); }
    ofstream logRecordStream(ioMap.at("log-record")); if (!logRecordStream) { throw runtime_error("Unable to open log file: " + ioMap.at("log-record")); }
    ofstream outMappingStream(ioMap.at("out-mappings")); if (!outMappingStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-mappings")); }
    ofstream outGraphStream(ioMap.at("out-graph")); if (!outGraphStream) { throw runtime_error("Unable to open output file: " + ioMap.at("out-graph")); }
    string outMappingBuffer; string outGraphBuffer; vector<LineData> linesData;

    // Read the first line of the input subset file, determining n and m if not provided
    readLines(inSubsetStream, linesData, 1); if (n == -1) { n = linesData[0].second[0]; } if (m == -1) { m = linesData[0].second[1]; }
    outMappingStream << m << "\n"; outGraphStream << n << "\n";

    // Set up Treeline, the rank function, and logging
    Treeline tl(n); int numTlNodes = n; int numTlEdges = 0; int numSubsetElements = 0; auto startTime = chrono::steady_clock::now(); 
    function<int(int nonResidualCount, int residualCount, int noneCount)> rankFunction = buildRankFunction(alpha, rho, nu);
    logRecordStream << "ENCODING SUBSETS WITH PARAMETERS: \n\tin-subsets = " << ioMap.at("in-subsets") << ",\n\tlog-record = " << ioMap.at("log-record") << "\n";
    logRecordStream << "\tout-mappings = " << ioMap.at("out-mappings") << ",\n\tout-graph = " << ioMap.at("out-graph") << "\n";
    logRecordStream << "\tn = " << n << ", m = " << m << ", k = " << k << ",\n\talpha = " << alpha << ", rho = " << rho << ", nu = " << nu << "\n\n";
    logRecordStream << "*** STARTING RUN ***\n";
    logRecordStream << "milliseconds \t subsetid \t nodes \t edges \t unencodedsize \t compression" << endl;

    // Encode the first k subsets
    for (SubsetID subsetID = 0; subsetID < min(k, m); subsetID++) { 
        if (subsetID % bufferSize == 0) { readLines(inSubsetStream, linesData, bufferSize, n); }
        vector<int>& subset = linesData[subsetID % bufferSize].second; numSubsetElements += subset.size();
        tl.recordSubset(subsetID, subset, rankFunction); 
    
        // Push all output and logging information
        if (subsetID % bufferSize == 0) { 
            auto endTime = chrono::steady_clock::now(); auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
            logRecordStream << elapsedTime << "\t" << subsetID << "\t" << numTlNodes << "\t" << numTlEdges << "\t" << numSubsetElements << 
            "\t" << static_cast<double>(100.0 * numTlEdges / numSubsetElements) << "%" << endl;
            outMappingStream << outMappingBuffer; outMappingBuffer.clear(); outGraphStream << outGraphBuffer; outGraphBuffer.clear(); }}

    // Encode the remaining subsets...
    for (SubsetID subsetID = k; subsetID < m; subsetID++) {
        if (subsetID % bufferSize == 0) { readLines(inSubsetStream, linesData, bufferSize, n); }
        vector<int>& subset = linesData[subsetID % bufferSize].second; numSubsetElements += subset.size();
        tl.recordSubset(subsetID, subset, rankFunction);

        // ...Additionally removing and documenting subsets now outside of the k window
        SubsetID removedSubsetID = subsetID - k; auto [removedNode, removedNodeChildren] = tl.removeSubset(removedSubsetID);
        numTlNodes += removedNodeChildren.size(); for (const auto& [node, nodeChildren] : removedNodeChildren) { numTlEdges += nodeChildren.size(); }
        outMappingBuffer += to_string(removedNode) + "\n"; for (const auto& [node, nodeChildren] : removedNodeChildren) { outGraphBuffer += to_string(node) + "," + stringSubset(nodeChildren) + "\n"; }

        // Push all output and logging information
        if (subsetID % bufferSize == 0) { 
            auto endTime = chrono::steady_clock::now(); auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
            logRecordStream << elapsedTime << "\t" << subsetID << "\t" << numTlNodes << "\t" << numTlEdges << "\t" << numSubsetElements << 
            "\t" << static_cast<double>(100.0 * numTlEdges / numSubsetElements) << "%" << endl;
            outMappingStream << outMappingBuffer; outMappingBuffer.clear(); outGraphStream << outGraphBuffer; outGraphBuffer.clear(); }}

    // Remove and document the last k subsets
    for (SubsetID removedSubsetID = max(0, m - k); removedSubsetID < m; removedSubsetID++) {
        auto [removedNode, removedNodeChildren] = tl.removeSubset(removedSubsetID);
        numTlNodes += removedNodeChildren.size(); for (const auto& [node, nodeChildren] : removedNodeChildren) { numTlEdges += nodeChildren.size(); }
        outMappingBuffer += to_string(removedNode) + "\n"; for (const auto& [node, nodeChildren] : removedNodeChildren) { outGraphBuffer += to_string(node) + "," + stringSubset(nodeChildren) + "\n"; }}

    // Push all output and logging information before returning
    auto endTime = chrono::steady_clock::now(); auto elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
    logRecordStream << elapsedTime << "\t" << (m - 1) << "\t" << numTlNodes << "\t" << numTlEdges << "\t" << numSubsetElements << 
    "\t" << static_cast<double>(100.0 * numTlEdges / numSubsetElements) << "%" << endl;
    logRecordStream << "*** RUN COMPLETED ***" << endl;
    outMappingStream << outMappingBuffer; outMappingBuffer.clear(); outGraphStream << outGraphBuffer; outGraphBuffer.clear();
    return;
}

// The function to span Treeline's interface with IO, fully verifying input-formatted Treeline DAG against 
// input-formatted subsets given IO locations and a logging / reading buffer size
void verify(const IOMap& ioMap, int bufferSize = 1000) {

    // Set up all io streams and buffers
    ifstream inSubsetStream(ioMap.at("in-subsets")); if (!inSubsetStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-subsets")); }
    ifstream inMappingStream(ioMap.at("in-mappings")); if (!inMappingStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-mappings")); }
    ifstream inGraphStream(ioMap.at("in-graph")); if (!inGraphStream) { throw runtime_error("Unable to open input file: " + ioMap.at("in-graph")); }
    ofstream logRecordStream(ioMap.at("log-record")); if (!logRecordStream) { throw runtime_error("Unable to open log file: " + ioMap.at("log-record")); }
    vector<LineData> linesData; 

    // Determine the sizes of encoded data n and m from the graph and mapping files
    readLines(inGraphStream, linesData, 1); int n = linesData[0].second[0];
    readLines(inMappingStream, linesData, 1); int m = linesData[0].second[0];

    // Set up Treeline and logging
    auto startTime = chrono::steady_clock::now(); 
    logRecordStream << "VERIFYING TREELINE WITH PARAMETERS: \ntin-subsets = " << ioMap.at("in-subsets") << ",\n\tin-mappings = " << ioMap.at("in-mappings") << ",\n\tin-graph = " << ioMap.at("in-graph") << "\n";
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
        numNodes += linesData.size(); for (const auto& [node, nodeChildren] : linesData) { tl.addNode(node, nodeChildren, 0); }
        if (!fileContinues) { 
            endTime = chrono::steady_clock::now(); elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
            logRecordStream << elapsedTime << "\t" << "Reconstituted " << numNodes << " nodes." << endl; break; }}

    // Read the subset mapping file in batches
    for (SubsetID subsetID = 0; subsetID < m; subsetID++) { 
        if (subsetID % bufferSize == 0) { 
            endTime = chrono::steady_clock::now(); elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
            logRecordStream << elapsedTime << "\t" << "Reconstituted " << subsetID << " subset mappings..." << endl;
            readLines(inMappingStream, linesData, bufferSize); }
        NodeID subsetNode = linesData[subsetID % bufferSize].second[0]; tl.subsetMapping[subsetID] = subsetNode; }
    endTime = chrono::steady_clock::now(); elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
    logRecordStream << elapsedTime << "\t" << "Reconstituted " << m << " subset mappings." << endl;
    logRecordStream << elapsedTime << "\t" << "RECONSTITUTION COMPLETE; VERIFYING..." << endl;

    // Verify the Treeline's encoded subsets against the input subsets in batches
    int numSubsetsVerified = 0; readLines(inSubsetStream, linesData, 1);
    while (true) {
        int endSubsetID = min(numSubsetsVerified + bufferSize, m);
        vector<SubsetID> requestedSubsetIDs; requestedSubsetIDs.reserve(bufferSize);
        for (SubsetID requestedSubsetID = numSubsetsVerified; requestedSubsetID < endSubsetID; requestedSubsetID++) { requestedSubsetIDs.push_back(requestedSubsetID); }
        map<SubsetID, vector<int>> requestedSubsets = tl.getSubsets(requestedSubsetIDs);
        readLines(inSubsetStream, linesData, bufferSize, n);
        for (SubsetID requestedSubsetID = numSubsetsVerified; requestedSubsetID < endSubsetID; requestedSubsetID++) {
            vector<int>& inputSubset = linesData[requestedSubsetID % bufferSize].second; vector<int>& requestedSubset = requestedSubsets.at(requestedSubsetID);
            unordered_set<int> inputSubsetSet(inputSubset.begin(), inputSubset.end()); 
            unordered_set<int> requestedSubsetSet(requestedSubset.begin(), requestedSubset.end());
            bool subsetVerified = (inputSubset.size() == requestedSubset.size()) && (inputSubsetSet == requestedSubsetSet);
            if (!subsetVerified) {
                endTime = chrono::steady_clock::now(); elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
                logRecordStream << elapsedTime << "\t" << "ERROR FOUND ON SUBSET " << requestedSubsetID << "\n" << endl;
                logRecordStream << "Input subset: (" << inputSubset.size() << " / {" << stringSubset(inputSubset) << "})\n";
                logRecordStream << "Subset upon request from Treeline: (" << requestedSubset.size() << " / {" << stringSubset(requestedSubset) << "})\n";
                logRecordStream << "*** ENDING RUN ON FAILURE ***\n";
                return; }          
        } 
        numSubsetsVerified = endSubsetID;
        endTime = chrono::steady_clock::now(); elapsedTime = chrono::duration_cast<chrono::milliseconds>(endTime - startTime).count();
        logRecordStream << elapsedTime << "\t" << "Subset 0 to " << numSubsetsVerified << " verified." << endl;  
        if (numSubsetsVerified == m) { logRecordStream << elapsedTime << "\t" << "ALL SUBSETS VERIFIED; ENCODING VERIFIED." << endl; break; }}
    logRecordStream << "*** ENDING RUN ***\n";
}