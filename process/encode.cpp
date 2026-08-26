
// Import utils (including Treeline)
using namespace std;
#include "utils.cpp"

int main(int argc, char** argv) {

    // Parse all inputs
    if (argc < 12) {
        cout << "Usage: ./encode \\ \n";
        cout << "\t (1-3) <input-carriers>, <input-metadata> <input-pointers> \\ \n";
        cout << "\t (4) <log> \\ \n";
        cout << "\t (5-8) <output-children> <output-pointers> <output-nodes> <output-mappings> \\ \n";
        cout << "\t (9-11) <k> <alpha> <buffer-size> \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-carriers", argv[1]}, {"in-metadata", argv[2]}, {"in-pointers", argv[3]},
        {"log", argv[4]}, 
        {"out-children", argv[5]}, {"out-pointers", argv[6]}, {"out-nodes", argv[7]}, {"out-mappings", argv[8]}};
    int k = stoi(argv[9]); int alpha = stoi(argv[10]); int bufferSize = stoi(argv[11]);

    // Encode into Treeline output
    encode(ioMap, k, alpha, bufferSize);
    return 0;
}
