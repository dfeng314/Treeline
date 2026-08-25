
// Import utils (including Treeline)
using namespace std;
#include "utils.cpp"

int main(int argc, char** argv) {

    // Parse all inputs
    if (argc < 12) {
        cout << "Usage: ./encode \\ \n";
        cout << "\t <input-carriers>, <input-metadata> \\ \n";
        cout << "\t <input-pointers>, <log-record-path> \\ \n";
        cout << "\t <output-children> <output-pointers> \\ \n";
        cout << "\t <output-nodes> <output-mappings> \\ \n";
        cout << "\t <k> <alpha> \\ \n";
        cout << "\t <buffer-size> \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-carriers", argv[1]}, {"in-metadata", argv[2]},
        {"in-pointers", argv[3]}, {"log-record", argv[4]}, 
        {"out-children", argv[5]}, {"out-pointers", argv[6]}, 
        {"out-nodes", argv[7]}, {"out-mappings", argv[8]}};
    int k = stoi(argv[9]); int alpha = stoi(argv[10]); 
    int bufferSize = stoi(argv[11]);

    // Encode into Treeline output
    encode(ioMap, k, alpha, bufferSize);
    return 0;
}
