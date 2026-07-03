
/* 
Build: g++ -std=c++20 verify.cpp -o verify
*/ 

// Import basic algorithms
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

// Import Treeline and utils
#include "Treeline.cpp"
#include "utils.cpp"

int main(int argc, char** argv) {

    // Parse all inputs
    if (argc < 6) { 
        cout << "Usage: \t ./verify \\ \n";
        cout << "\t <input-subsets-path> <input-mappings> \\ \n";
        cout << "\t <input-graph> <log-record-path> <buffer-size> \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-subsets", argv[1]}, {"in-mappings", argv[2]}, 
        {"in-graph", argv[3]}, {"log-record", argv[4]}};
    int bufferSize = stoi(argv[5]);

    // Verify Treeline output
    verify(ioMap, bufferSize);
    return 0;
}
