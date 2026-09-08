
// Import basic algorithms
#pragma once
#include <algorithm>
#include <functional>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;

// Rename types for readability
template <typename K, typename V>
using map = unordered_map<K, V>;
using NodeID = int; using SubDNodeID = int; using MultisetID = int;

// A helper function to efficiently allocate the contents of one vector into the end of another
void addVector(vector<int>& deposit, const vector<int>& toAdd) {
    deposit.reserve(deposit.size() + toAdd.size());
    deposit.insert(deposit.end(), toAdd.begin(), toAdd.end()); }

// A helper function to efficiently get a map value, or -1 if the key does not exist
int getWithDefault(const map<int, int>& mapping, int key) {
    auto it = mapping.find(key); return (it != mapping.end()) ? it->second : -1; }

// A function to calculate the default rank of a node from its overlap with the multiset and multiset recency
long long defaultRankFunction(int overlap, int multisetSize, MultisetID recMultisetID, MultisetID curMultisetID) { return overlap; }

/* A Treeline object is a data structure that efficiently compresses non-random, overlapping multisets of n 
    elements using an internal DAG, such that each node induces a downstream tree with a leafset of recorded 
    elements. It supports (1) recording multisets, (2) removing multisets, and (3) getting multisets.
*/
class Treeline {
public:

    /* A Treeline object records the number of element leaf nodes (n), 
        the ID of the next node to be allocated (nextNode),
        a mapping from multisets to nodes, and
        maps from node ID to: 
            children, parents (vectors), 
            the number of multisets mapping to the node, and
            the last current multiset using (upstream of) the node
    */
    int n, nextNode;
    map<MultisetID, NodeID> multisetMapping;
    map<NodeID, vector<NodeID>> parents, children;
    map<NodeID, int> multisetCounts;
    map<NodeID, MultisetID> recMultisets;
    
    // A function to add a node with given size to the DAG
    NodeID addNode() {
        NodeID nodeID = nextNode++;
        parents[nodeID] = {}; children[nodeID] = {};
        multisetCounts[nodeID] = 0; recMultisets[nodeID] = -1;
        return nodeID; 
    }
    
    // The constructor, by which we trivially add n leaf nodes to initialize the DAG
    Treeline(int n): n(n), nextNode(0) { for (NodeID leaf = 0; leaf < n; leaf++) { addNode(); } }

    // A function to add a node with specific forced ID and children to the DAG,
    // generally used for minimal Treeline reconstitution from saved output
    void addNode(NodeID nodeID, const vector<NodeID>& nodeChildren) {
        parents[nodeID] = {}; addVector(children[nodeID], nodeChildren);
        multisetCounts[nodeID] = 0; recMultisets[nodeID] = -1;
    }

    // A function to remove a source node from the DAG and return its children
    vector<NodeID> removeSourceNode(NodeID node) {
        vector<NodeID> nodeChildren = move(children[node]);
        for (NodeID nodeChild : nodeChildren) { erase(parents[nodeChild], node); }
        parents.erase(node); children.erase(node); multisetCounts.erase(node); recMultisets.erase(node);
        return nodeChildren;
    }

    // A function to connect a node with a set of children 
    void connect(NodeID node, const vector<NodeID>& nodeChildren) {
        addVector(children[node], nodeChildren);
        for (NodeID nodeChild : nodeChildren) { parents[nodeChild].push_back(node); } }

    // A function to disconnect a node from a vector of children
    void disconnect(NodeID node, const vector<NodeID>& nodeChildren) {

        // Remove the node from each node child's parent list, additionally recording the number of each child
        map<NodeID, int> nodeChildrenCounts; 
        for (NodeID nodeChild : nodeChildren) { 
            nodeChildrenCounts[nodeChild]++;
            auto it = find(parents[nodeChild].begin(), parents[nodeChild].end(), node);
            parents[nodeChild].erase(it);
        }

        // Iterate over the node's children list, removing all children according to their requested counts
        children[node].erase(
            remove_if(children[node].begin(), children[node].end(), [&nodeChildrenCounts](NodeID nodeChild) { 
                int nodeChildrenCount = getWithDefault(nodeChildrenCounts, nodeChild); if (nodeChildrenCount < 1) { return false; }
                nodeChildrenCounts[nodeChild]--; return true; }),
            children[node].end());
    }

    // A function to create and return a new coalesce node between a node and some children
    NodeID coalesce(NodeID node, const vector<NodeID>& nodeChildren) {
        NodeID coalNode = addNode();
        disconnect(node, nodeChildren);
        connect(node, {coalNode}); connect(coalNode, nodeChildren);
        return coalNode;
    }

    // A function to check if a node is an element leaf
    bool isLeaf(NodeID node) const { return node < n; }

    // A function to determine the total number of nodes and edges in the DAG
    pair<int, int> size() const {
        int numNodes = 0, numEdges = 0;
        for (const auto& [node, nodeChildren] : children) { numNodes++; numEdges += nodeChildren.size(); }
        return {numNodes, numEdges};
    }

    // A function to return a topological ordering of the DAG from a set of starting leaves, additionally 
    // returning "residual" nodes: those reachable from the start but whose children were not all considered
    pair<vector<NodeID>, vector<NodeID>> getTopologicalOrdering(const unordered_set<NodeID>& startLeaves) const {
        vector<NodeID> order, residuals;
        map<NodeID, int> childrenConsideredCount;
        deque<NodeID> fifoQueue(startLeaves.begin(), startLeaves.end());

        // Examine each queued node's parents and note that one additional child of the parent has been considered
        while(!fifoQueue.empty()) {
            NodeID node = fifoQueue.front(); order.push_back(node); fifoQueue.pop_front();
            for (NodeID nodeParent : parents.at(node)) {
                childrenConsideredCount[nodeParent]++;

                // If the parent's children have now all been considered, queue them for the ordering
                if (childrenConsideredCount[nodeParent] == children.at(nodeParent).size()) {
                    fifoQueue.push_back(nodeParent);
                }}}

        // Determine residuals as remaining nodes with unconsidered children
        for (const auto& [node, consideredChildCount] : childrenConsideredCount) {
            if (consideredChildCount < children.at(node).size()) { residuals.push_back(node); }}
        return {order, residuals};
    }

    /* The critical function to record a multiset of elements in the Treeline:
        (1) Get a initial topological ordering from multiset's element leaves 
        (2) Leverage this ordering to  
        (3) Leverage this ordering, backwards, to compute maximum ancestor ranks
        (4) Compute a second topological ordering of the sub-DAG, secondarily ordered by max ancestor rank, 
        (5) Iterate forwards through this second ordering to tag active nodes and determine coalescence, and
        (6) Alter the original graph, recording the node mapping to the given multiset ID
    */
    void recordMultiset(MultisetID multisetID, const vector<int>& multiset, const function<long long(int, int, MultisetID, MultisetID)>& rankFunction = defaultRankFunction) {
        if (multiset.empty()) { multisetMapping[multisetID] = -1; return; }

        // (1) Get a topological ordering from the multiset elements, inducing DAG / sub-DAG node ID bijections
        unordered_set<NodeID> leafSet(multiset.begin(), multiset.end());
        auto [subIDToID, residuals] = getTopologicalOrdering(leafSet);
        const int multisetSize = multiset.size(); const int numLeafNodes = leafSet.size(); 
        const int numSubDNonResiduals = subIDToID.size(); addVector(subIDToID, residuals); 
        const int numSubDNodes = subIDToID.size();
        map<NodeID, SubDNodeID> idToSubID; for (SubDNodeID subDNode = 0; subDNode < numSubDNodes; subDNode++) { idToSubID[subIDToID[subDNode]] = subDNode; }

        // (2) Calculate overlaps and ranks via ordering iteration, also saving active tags from intermediate computation
        vector<int> overlaps(numSubDNodes); for (NodeID leaf : multiset) { overlaps[idToSubID[leaf]]++; }
        vector<int> activeCounts = overlaps;
        for (SubDNodeID subDNode = 0; subDNode < numSubDNonResiduals; subDNode++) {
            for (NodeID nodeParent : parents.at(subIDToID[subDNode])) {
                overlaps[idToSubID[nodeParent]] += overlaps[subDNode]; }}
        vector<long long> maxRanks(numSubDNodes);
        for (SubDNodeID subDNode = 0; subDNode < numSubDNodes; subDNode++) {
            maxRanks[subDNode] = rankFunction(overlaps[subDNode], multisetSize, recMultisets.at(subIDToID[subDNode]), multisetID); }

        // (3) Calculate maximum ancestor rank of each node via backwards iteration through, only considering 
        // non-residual nodes (we again only require parent consideration)
        for (SubDNodeID subDNode = numSubDNonResiduals - 1; subDNode >= 0; subDNode--) {
            for (NodeID nodeParent : parents.at(subIDToID[subDNode])) {
                maxRanks[subDNode] = max(maxRanks[subDNode], maxRanks[idToSubID[nodeParent]]); }}

        // (4) Compute the second topological ordering on this sub-DAG, tiebreaking 
        // by max ancestor rank (excluding leaves, which trivially precede the ordering).
        // Set up a priority queue initialized with leaf nodes, and for each node note that all parents have been considered,
        // recording the parent if all children have been considered (only non-residual nodes will be checked by this queue)        
        vector<SubDNodeID> taggingOrder; taggingOrder.reserve(numSubDNodes - numLeafNodes);
        vector<SubDNodeID> numSubDChildrenConsidered(numSubDNodes);
        priority_queue<pair<long long, SubDNodeID>> priorityQueue;
        for (SubDNodeID subDLeaf = 0; subDLeaf < numLeafNodes; subDLeaf++) { priorityQueue.push({maxRanks[subDLeaf], subDLeaf}); }
        while (!priorityQueue.empty()) {
            auto [maxRank, subDNode] = priorityQueue.top(); priorityQueue.pop();
            if (subDNode >= numLeafNodes) { taggingOrder.push_back(subDNode); }
            for (NodeID nodeParent : parents.at(subIDToID[subDNode])) {
                SubDNodeID subDNodeParent = idToSubID[nodeParent];
                numSubDChildrenConsidered[subDNodeParent]++;
                if (numSubDChildrenConsidered[subDNodeParent] == children.at(subIDToID[subDNodeParent]).size()) {
                    priorityQueue.push({maxRanks[subDNodeParent], subDNodeParent});
                }
            }}

        // Manually add residual nodes to the ordering 
        for (SubDNodeID subDResidualNode = numSubDNonResiduals; subDResidualNode < numSubDNodes; subDResidualNode++) { priorityQueue.push({maxRanks[subDResidualNode], subDResidualNode}); }
        while (!priorityQueue.empty()) {
            auto [maxRank, subDNode] = priorityQueue.top(); priorityQueue.pop();
            taggingOrder.push_back(subDNode);
        }

        // (5) Tag active nodes and determine coalescence by this second ordering, updating nodes' last multiset IDs simultaneously
        vector<pair<NodeID, vector<NodeID>>> coalesceRecords;
        for (NodeID leaf : multiset) { recMultisets[leaf] = multisetID; }
        for (SubDNodeID subDNode : taggingOrder) {

            // Determine all active children of each node in the ordering
            const auto& nodeSubDChildren = children.at(subIDToID[subDNode]);
            vector<SubDNodeID> activeChildren; activeChildren.reserve(nodeSubDChildren.size());
            for (NodeID nodeChild : nodeSubDChildren) {
                SubDNodeID subDNodeChild = getWithDefault(idToSubID, nodeChild); if (subDNodeChild == -1) { continue; }
                if (activeCounts[subDNodeChild] > 0) { activeCounts[subDNodeChild]--; activeChildren.push_back(subDNodeChild); }}

            // If there's only 1 active child, reverse the active count and continue (we aren't using the considered node)
            if (activeChildren.size() == 1) { activeCounts[activeChildren[0]]++; continue; }

            // If all children are active, update ourselves with an active count and last used ID; this node will be used
            if (activeChildren.size() == nodeSubDChildren.size()) {
                recMultisets[subIDToID[subDNode]] = multisetID;
                activeCounts[subDNode]++;
                continue; }

            // If some of the children are active, slate all original IDs for coalescence
            if (activeChildren.size() > 1) {
                vector<NodeID> coalesceChildren; coalesceChildren.reserve(activeChildren.size());
                for (SubDNodeID subDNodeChild : activeChildren) { coalesceChildren.push_back(subIDToID[subDNodeChild]); }
                coalesceRecords.emplace_back(subIDToID[subDNode], move(coalesceChildren)); }
        }

        // (6) Create a node linking to every coalesced / remaining active node if more than 1 exists, mapping the multiset ID to this node
        vector<NodeID> linkedNodes; linkedNodes.reserve(coalesceRecords.size() + numSubDNodes);
        for (const auto& [node, coalesceChildren] : coalesceRecords) { 
            NodeID coalescedNode = coalesce(node, coalesceChildren); recMultisets[coalescedNode] = multisetID;
            linkedNodes.push_back(coalescedNode); }
        for (SubDNodeID subDNode = 0; subDNode < numSubDNodes; subDNode++) { 
            while (activeCounts[subDNode] > 0) { activeCounts[subDNode]--; linkedNodes.push_back(subIDToID[subDNode]); }}
        NodeID multisetNode = linkedNodes[0]; 
        if (linkedNodes.size() > 1) { multisetNode = addNode(); connect(multisetNode, linkedNodes); recMultisets[multisetNode] = multisetID; }
        multisetMapping[multisetID] = multisetNode; multisetCounts[multisetNode]++;
    }

    // A function to remove a multiset by deleting the multiset mapping and iteratively 
    // deleting / propagating deletion to all otherwise unused downstream non-leaf nodes,
    // returning the multiset node ID and the removed nodes' children
    pair<NodeID, vector<pair<NodeID, vector<NodeID>>>> removeMultiset(MultisetID multisetID) {
        NodeID multisetNode = multisetMapping[multisetID]; if (multisetNode == -1) { return {-1, {}}; }
        multisetMapping.erase(multisetID); multisetCounts[multisetNode]--;

        // Propagate the deletion of nodes that are internal, non-multiset-mapped, and have no parents (We could equivalently
        // check that nodes are not used by an alternate recent multiset, removing the need for multiset counts altogether, 
        // but this would restrict deletions to the oldest remaining multiset (effectively a data structure pop operation), 
        // which is sufficient in SNP compression but less generally flexible as a data structure)
        vector<pair<NodeID, vector<NodeID>>> removedNodesChildren; deque<NodeID> fifoQueue = {multisetNode};
        while (!fifoQueue.empty()) {
            NodeID node = fifoQueue.front(); fifoQueue.pop_front();
            if (isLeaf(node) || parents[node].size() > 0 || multisetCounts[node] > 0) { continue; }
            vector<NodeID> removedNodeChildren = removeSourceNode(node);
            fifoQueue.insert(fifoQueue.end(), removedNodeChildren.begin(), removedNodeChildren.end());
            removedNodesChildren.emplace_back(node, move(removedNodeChildren));
        }
        return {multisetNode, removedNodesChildren};
    }

    // A function to recursively determine the leafset of a node and its descendants, used to re-derive multisets
    void fillMapping(map<NodeID, vector<int>>& nodeMultisets, NodeID node) const {
        if (nodeMultisets.contains(node)) { return; }
        if (isLeaf(node)) { nodeMultisets[node] = {node}; return; }
        for (NodeID nodeChild : children.at(node)) { 
            fillMapping(nodeMultisets, nodeChild); 
            addVector(nodeMultisets[node], nodeMultisets.at(nodeChild)); }
    }

    // A function to get and return a set of requested multisets by recursive leafset fill
    map<MultisetID, vector<int>> getMultisets(const vector<MultisetID>& requestedMultisetIDs) const {
        map<NodeID, vector<int>> nodeMultisets; map<MultisetID, vector<int>> requestedMultisets;
        for (MultisetID multisetID : requestedMultisetIDs) {
            NodeID multisetNode = multisetMapping.at(multisetID); 
            if (multisetNode == -1) { requestedMultisets[multisetID] = {}; continue; }
            fillMapping(nodeMultisets, multisetNode); 
            requestedMultisets[multisetID] = nodeMultisets[multisetNode]; }
        return requestedMultisets;
    }
};
