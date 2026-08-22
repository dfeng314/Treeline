
// Import utils (including Treeline)
using namespace std;
#include "utils.cpp"

unordered_set<string> parseDegreeString(const string& degreeStr) {
    unordered_set<string> degrees;
    stringstream stringStream(degreeStr); string nextToken;
    while (getline(stringStream, nextToken, '-')) { degrees.insert(nextToken); }
    return degrees;
}

int main(int argc, char** argv) {

    // Parse all inputs
    if (argc < 11) {
        cout << "Usage: ./reduce \\ \n";
        cout << "\t <in-children> <in-mappings> <in-nodes> <in-pointers> \\ \n";
        cout << "\t <log-record-path> \\ \n";
        cout << "\t <out-children> <out-mappings> <out-nodes> <out-pointers> \\ \n";
        cout << "\t <banned-degrees> <buffer-size> \\ \n";
        return 1; }
    IOMap ioMap = {
        {"in-children", argv[1]}, {"in-mappings", argv[2]}, {"in-nodes", argv[3]}, {"in-pointers", argv[4]},
        {"log-record", argv[5]},
        {"out-children", argv[6]}, {"out-mappings", argv[7]}, {"out-nodes", argv[8]}, {"out-pointers", argv[9]}};
    unordered_set<string> bannedDegrees = parseDegreeString(argv[10]);
    int bufferSize = stoi(argv[11]);

    // Encode into Treeline output
    reduce(ioMap, bannedDegrees, bufferSize);
    return 0;
}
