
// Import utils
using namespace std;
#include "utils.cpp"

int main(int argc, char** argv) {

    // Parse all inputs
    if (argc < 14) {
        cout << "Usage: ./incodevert \\ \n";
        cout << "\t (1-2) <input-vcf> <input-region> \\ \n";
        cout << "\t (3) <log> \\ \n";
        cout << "\t (4-8) <output-children> <output-mappings> <output-metadata> <output-nodes> <output-pointers> \\ \n";
        cout << "\t (9-13) <unphased> <k> <alpha> <rare-freq-hom-write> <buffer-size> \\ \n";
        cout << "\t \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-vcf", argv[1]}, 
        {"log", argv[3]}, 
        {"out-children", argv[4]}, {"out-mappings", argv[5]}, {"out-metadata", argv[6]}, {"out-nodes", argv[7]}, {"out-pointers", argv[8]}};
    string region = argv[2]; 
    bool unphased = stoi(argv[9]); int k = stoi(argv[10]); int alpha = stoi(argv[11]); float rareFreqHomWrite = stof(argv[12]); int bufferSize = stoi(argv[13]);

    // Encode into Treeline output
    incodevert(ioMap, region, unphased, k, alpha, rareFreqHomWrite, bufferSize);
    return 0;
}
