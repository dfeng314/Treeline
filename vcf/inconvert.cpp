
// Import utils
using namespace std;
#include "utils.cpp"

int main(int argc, char** argv) {

    // Parse all inputs
    if (argc < 9) {
        cout << "Usage: ./inconvert \\ \n";
        cout << "\t <vcf-path> <log-record-path> \\ \n";
        cout << "\t <output-carriers> <output-pointers> \\ \n";
        cout << "\t <output-metadata> \\ \n";
        cout << "\t <region> <unphased> \\ \n";
        cout << "\t <buffer-size> \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-vcf", argv[1]}, {"log-record", argv[2]}, 
        {"out-carriers", argv[3]}, {"out-pointers", argv[4]}, 
        {"out-metadata", argv[5]}};
    string region = argv[6]; bool unphased = stoi(argv[7]); 
    int bufferSize = stoi(argv[8]);

    // Encode into Treeline output
    inconvert(ioMap, region, unphased, bufferSize);
    return 0;
}
