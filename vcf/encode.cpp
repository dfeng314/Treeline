
// Import utils (including Treeline)
using namespace std;
#include "utils.cpp"

int main(int argc, char** argv) {

    // Parse all inputs
    if (argc < 13) {
        cout << "Usage: ./encode \\ \n";
        cout << "\t <input-multisets-path> <log-record-path> \\ \n";
        cout << "\t <output-children> <output-pointers> \\ \n";
        cout << "\t <output-nodes> <output-mappings> <output-metadata> \\ \n";
        cout << "\t <region> <unphased> <k> <alpha> \\ \n";
        cout << "\t <buffer-size> \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-vcf", argv[1]}, {"log-record", argv[2]}, 
        {"out-children", argv[3]}, {"out-pointers", argv[4]}, 
        {"out-nodes", argv[5]}, {"out-mappings", argv[6]}, {"out-metadata", argv[7]}};
    string region = argv[8]; bool unphased = stoi(argv[9]); 
    int k = stoi(argv[10]); int alpha = stoi(argv[11]); 
    int bufferSize = stoi(argv[12]);

    // Encode into Treeline output
    encode(ioMap, region, unphased, k, alpha, bufferSize);
    return 0;
}
