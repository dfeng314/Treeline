
// Import utils (including Treeline)
using namespace std;
#include "utils.cpp"

int main(int argc, char** argv) {

    // Parse all inputs
    if (argc < 10) {
        cout << "Usage: ./verify \\ \n";
        cout << "\t (1-3) <input-carriers> <input-metadata> <input-carrier-pointers> \\ \n";
        cout << "\t (4-7) <input-children> <input-mappings> <input-nodes> <input-children-pointers> \\ \n";
        cout << "\t (8) <log> \\ \n";
        cout << "\t (9) <buffer-size> \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-carriers", argv[1]}, {"in-metadata", argv[2]}, {"in-carrier-pointers", argv[3]},
        {"in-children", argv[4]}, {"in-mappings", argv[5]}, {"in-nodes", argv[6]}, {"in-children-pointers", argv[7]},
        {"log", argv[8]}};
    int bufferSize = stoi(argv[9]);

    // Verify Treeline output against carrier inputs
    verify(ioMap, bufferSize);
    return 0;
}
