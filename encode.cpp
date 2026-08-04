
/* 
Build: g++ -std=c++20 encode.cpp -o encode
*/ 

using namespace std;

// Import Treeline and utils
#include "Treeline.cpp"
#include "utils.cpp"

int main(int argc, char** argv) {

    // Parse all inputs
    if (argc < 10) {
        cout << "Usage: ./encode \\ \n";
        cout << "\t <input-multisets-path> <log-record-path> \\ \n";
        cout << "\t <output-mappings> <output-graph> \\ \n";
        cout << "\t <n> <m> <k> <alpha> \\ \n";
        cout << "\t <buffer-size> \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-multisets", argv[1]}, {"log-record", argv[2]}, 
        {"out-mappings", argv[3]}, {"out-graph", argv[4]}};
    int n = stoi(argv[5]); int m = stoi(argv[6]); 
    int k = stoi(argv[7]); int alpha = stoi(argv[8]); 
    int bufferSize = stoi(argv[9]);

    // Encode into Treeline output
    encode(ioMap, n, m, k, alpha, bufferSize);
    return 0;
}
