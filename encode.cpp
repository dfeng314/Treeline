
/* 
Build: g++ -std=c++20 encode.cpp -o encode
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
    if (argc < 12) { 
        cout << "Usage: ./encode \\ \n";
        cout << "\t <input-subsets-path> <log-record-path> \\ \n";
        cout << "\t <output-mappings> <output-graph> \\ \n";
        cout << "\t <n> <m> <k> <alpha> <rho> <nu> \\ \n";
        cout << "\t <buffer-size> \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-subsets", argv[1]}, {"log-record", argv[2]}, 
        {"out-mappings", argv[3]}, {"out-graph", argv[4]}};
    int n = stoi(argv[5]); int m = stoi(argv[6]); int k = stoi(argv[7]);
    int alpha = stoi(argv[8]); int rho = stoi(argv[9]); int nu = stoi(argv[10]);
    int bufferSize = stoi(argv[11]);

    // Encode into Treeline output
    encode(ioMap, n, m, k, alpha, rho, nu, bufferSize);
    return 0;
}
