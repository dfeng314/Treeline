
// Import utils
using namespace std;
#include "utils.cpp"

int main(int argc, char** argv) {

    // Parse all inputs
    if (argc < 13) {
        cout << "Usage: ./incodevert \\ \n";
        cout << "\t (1-2) <input-vcf> <input-region> \\ \n";
        cout << "\t (3) <log> \\ \n";
        cout << "\t (4-8) <output-children> <output-mappings> <output-metadata> <output-nodes> <output-pointers> \\ \n";
        cout << "\t (9-12) <k> <alpha> <rare-freq-hom-write> <buffer-size> \\ \n";
        cout << "\t \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-vcf", argv[1]}, 
        {"log", argv[3]}, 
        {"out-children", argv[4]}, {"out-mappings", argv[5]}, {"out-metadata", argv[6]}, {"out-nodes", argv[7]}, {"out-pointers", argv[8]}};
    string region = argv[2]; 
    int k = stoi(argv[9]); int alpha = stoi(argv[10]); float rareFreqHomWrite = stof(argv[11]); int bufferSize = stoi(argv[12]);

    // Encode into Treeline output
    incodevert(ioMap, region, k, alpha, rareFreqHomWrite, bufferSize);
    return 0;
}
