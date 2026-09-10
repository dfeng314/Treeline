
// Import utils
using namespace std;
#include "utils.cpp"

int main(int argc, char** argv) {

    // Parse all inputs
    if (argc < 10) {
        cout << "Usage: ./inconvert \\ \n";
        cout << "\t (1-2) <input-vcf> <input-region> \\ \n";
        cout << "\t (3) <log> \\ \n";
        cout << "\t (4-6) <output-carriers> <output-metadata> <output-pointers> \\ \n";
        cout << "\t (7-9) <unphased> <rare-freq-hom-write> <buffer-size> \\ \n";
        cout << "\t \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-vcf", argv[1]}, 
        {"log", argv[3]}, 
        {"out-carriers", argv[4]}, {"out-metadata", argv[5]}, {"out-pointers", argv[6]}};
    string region = argv[2]; 
    bool unphased = stoi(argv[7]); float rareFreqHomWrite = stof(argv[8]); int bufferSize = stoi(argv[9]);

    // Encode into Treeline output
    inconvert(ioMap, region, unphased, rareFreqHomWrite, bufferSize);
    return 0;
}
