
// Make basic imports for general data structures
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
using NodeID = int; using SubDNodeID = int; using SubsetID = int;

// A helper function to efficiently allocate the contents of one vector into the end of another
void addVector(vector<int>& deposit, const vector<int>& toAdd) {
    deposit.reserve(deposit.size() + toAdd.size());
    deposit.insert(deposit.end(), toAdd.begin(), toAdd.end()); }

// A function to calculate the default rank of a node from its capture count and subset recency
int defaultRankFunction(int captureCount, int subsetSize, SubsetID recentSubsetID, SubsetID curSubsetID) { return captureCount; }

/* A Treeline object is a data structure that efficiently compresses non-random, overlapping subsets of n 
    elements using an internal DAG such that each node induces a downstream tree with a leafset of recorded 
    elements. It supports (1) recording subsets, (2) removing subsets, and (3) getting subsets.
*/
class Treeline {
public:

    /* A Treeline object records the number of element leaf nodes (n), 
        the ID of the next node to be allocated (nextNode),
        a mapping from subsets to nodes, and
        maps from node ID to: 
            children and parents (vectors), 
            size (number of leaf descendants),
            subset count (the number of subsets linking to a node),
            and the most recent subset upstream ("using") the node
    */
    int n, nextNode;
    map<SubsetID, NodeID> subsetMapping;
    map<NodeID, vector<NodeID>> parents, children;
    map<NodeID, int> sizes; map<NodeID, int> subCounts;
    map<NodeID, SubsetID> recentSubsets;
    
    // A function to add a node with given size to the DAG
    NodeID addNode(int size) {
        NodeID nodeID = nextNode++;
        parents[nodeID] = {}; children[nodeID] = {};
        sizes[nodeID] = size; subCounts[nodeID] = 0; recentSubsets[nodeID] = -1;
        return nodeID;
    }
    
    // The constructor, by which we trivially add n leaf nodes to initialize the DAG
    Treeline(int n): n(n), nextNode(0) { for (NodeID leaf = 0; leaf < n; leaf++) { addNode(1); } }

    // A function to add a node with a specific, forced ID, children, and size to the DAG,
    // generally used for minimal Treeline reconstitution from saved output
    void addNode(NodeID nodeID, const vector<NodeID>& nodeChildren, int size) {
        parents[nodeID] = {}; addVector(children[nodeID], nodeChildren);
        sizes[nodeID] = size; subCounts[nodeID] = 0; recentSubsets[nodeID] = -1;
    }

    // A function to delete a source node from the DAG and return its children
    vector<NodeID> deleteSourceNode(NodeID node) {
        vector<NodeID> nodeChildren = move(children[node]);
        for (NodeID nodeChild : nodeChildren) { 
            auto it = find(parents[nodeChild].begin(), parents[nodeChild].end(), node);
            if (it != parents[nodeChild].end()) { parents[nodeChild].erase(it); }}
        parents.erase(node); children.erase(node); sizes.erase(node); subCounts.erase(node); recentSubsets.erase(node);
        return nodeChildren;
    }

    // A function to connect a node with a set of children 
    void connect(NodeID node, const vector<NodeID>& nodeChildren) {
        addVector(children[node], nodeChildren);
        for (NodeID nodeChild : nodeChildren) { parents[nodeChild].push_back(node); }
    }

    // A function to disconnect a node from a vector of children
    void disconnect(NodeID node, const vector<NodeID>& nodeChildren) {
        map<NodeID, int> nodeChildrenCounts; for (NodeID nodeChild : nodeChildren) { nodeChildrenCounts[nodeChild]++; }
        children[node].erase( 
            remove_if( children[node].begin(), children[node].end(), [&nodeChildrenCounts](NodeID nodeChild) { 
                if (!nodeChildrenCounts.contains(nodeChild) || nodeChildrenCounts[nodeChild] == 0) { return false; } 
                nodeChildrenCounts[nodeChild]--; return true;}),
            children[node].end());
        for (NodeID nodeChild : nodeChildren) { 
            auto it = find(parents[nodeChild].begin(), parents[nodeChild].end(), node);
            if (it != parents[nodeChild].end()) { parents[nodeChild].erase(it); }}
    }

    // A function to create and return a new coalesce node between a node and some children
    NodeID coalesce(NodeID node, const vector<NodeID>& nodeChildren) {
        int totalSize = 0; for (NodeID nodeChild : nodeChildren) { totalSize += sizes[nodeChild]; }
        NodeID coalNode = addNode(totalSize);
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

    // A function to return a topological ordering of the DAG from a subset of starting leaves, additionally 
    // returning "residual" nodes: those reachable from the start but whose children were not all considered
    pair<vector<NodeID>, vector<NodeID>> getTopologicalOrdering(const unordered_set<NodeID>& startLeaves) const {
        vector<NodeID> order, residuals;
        map<NodeID, int> childrenConsideredCount;
        deque<NodeID> fifoQueue(startLeaves.begin(), startLeaves.end());

        // Examine each node's parents and note that one additional child of the parent has been considered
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

    // A function to propagate a recent subset ID to all nodes downstream of a node
    void propRecentSubset(SubsetID subsetID, NodeID node) {
        deque<NodeID> fifoQueue({node});
        while(!fifoQueue.empty()) {
            NodeID node = fifoQueue.front(); fifoQueue.pop_front();
            recentSubsets[node] = subsetID;
            for (NodeID nodeChild : children.at(node)) { fifoQueue.push_back(nodeChild); }}
    }

    /* The critical function to record a subset of elements in the Treeline:
        (1) Get a initial topological ordering from the subset
        (2) Leverage this ordering to calculate nonresidual, residual, and none counts and resulting ranks
        (3) Iterate backwards through the ordering to compute maximum ancestor ranks
        (4) Compute a second topological ordering of the sub-DAG, tiebreaking by max ancestor rank, 
        (5) Iterate forwards through this second ordering to perform tagging and determine coalescence nodes, and
        (6) Alter the original graph, recording a node mapping to the given subset ID, and upate all mappings
        */
    void recordSubset(SubsetID subsetID, const vector<int>& subset, const function<int(int, int, int, int)>& rankFunction = defaultRankFunction) {
        if (subset.empty()) { subsetMapping[subsetID] = -1; return; }

        // (1) Get a topological ordering from the subset elements, original / induced sub-DAG ID bijections, and sub-DAG node sizes
        unordered_set<NodeID> leafSet(subset.begin(), subset.end());
        auto [subIDToID, residuals] = getTopologicalOrdering(leafSet);
        const int subsetSize = subset.size();
        const int numLeafNodes = leafSet.size(); const int numSubDNonResiduals = subIDToID.size(); const int numSubDNodes = numSubDNonResiduals + residuals.size();
        addVector(subIDToID, residuals);
        map<NodeID, SubDNodeID> idToSubID; for (SubDNodeID subDNode = 0; subDNode < numSubDNodes; subDNode++) { idToSubID[subIDToID[subDNode]] = subDNode; }

        // (2) Compute all initial ranks from capture counts
        vector<int> captureCounts(numSubDNodes);
        for (NodeID leaf : subset) { captureCounts[idToSubID[leaf]]++; }
        for (SubDNodeID subDNode = 0; subDNode < numSubDNonResiduals; subDNode++) {
            for (NodeID nodeParent : parents.at(subIDToID[subDNode])) {
                captureCounts[idToSubID[nodeParent]] += captureCounts[subDNode]; }}
        vector<int> maxRanks(numSubDNodes);
        for (SubDNodeID subDNode = 0; subDNode < numSubDNodes; subDNode++) {
            maxRanks[subDNode] = rankFunction(captureCounts[subDNode], subsetSize, recentSubsets.at(subIDToID[subDNode]), subsetID); }

        // (3) Iterate backwards through this sub-DAG to compute the maximum ancestor rank of each node, only considering 
        // non-residual nodes (we again only require parent consideration)
        for (SubDNodeID subDNode = numSubDNonResiduals - 1; subDNode >= 0; subDNode--) {
            for (NodeID nodeParent : parents.at(subIDToID[subDNode])) {
                maxRanks[subDNode] = max(maxRanks[subDNode], maxRanks[idToSubID[nodeParent]]); }}

        // (4) Compute a second topological ordering on this sub-DAG, tiebreaking by max ancestor rank for tagging order
        vector<SubDNodeID> taggingOrder; taggingOrder.reserve(numSubDNodes);
        vector<SubDNodeID> numSubDChildrenConsidered(numSubDNodes);
        vector<pair<int, SubDNodeID>> subDLeafPriorities; subDLeafPriorities.reserve(numLeafNodes);
        for (SubDNodeID subDLeaf = 0; subDLeaf < numLeafNodes; subDLeaf++) { subDLeafPriorities.push_back({maxRanks[subDLeaf], subDLeaf}); }
        priority_queue<pair<int, SubDNodeID>> priorityQueue(subDLeafPriorities.begin(), subDLeafPriorities.end());
        while (!priorityQueue.empty()) {
            auto [maxRank, subDNode] = priorityQueue.top(); priorityQueue.pop();
            taggingOrder.push_back(subDNode);

            // Only non-residual nodes will be checked by this queue; consider each sub-DAG parent and note that one additional
            // child of the parent has been considered - if all children have been considered, queue them for the ordering
            for (NodeID nodeParent : parents.at(subIDToID[subDNode])) {
                SubDNodeID subDNodeParent = idToSubID[nodeParent];
                numSubDChildrenConsidered[subDNodeParent]++;
                if (numSubDChildrenConsidered[subDNodeParent] == children.at(subIDToID[subDNodeParent]).size()) {
                    priorityQueue.push({maxRanks[subDNodeParent], subDNodeParent});
                }
            }}

        // Manually add the residual nodes to the queue and determine rank ordering 
        for (SubDNodeID subDResidualNode = numSubDNonResiduals; subDResidualNode < numSubDNodes; subDResidualNode++) { priorityQueue.push({maxRanks[subDResidualNode], subDResidualNode}); }
        while (!priorityQueue.empty()) {
            auto [maxRank, subDNode] = priorityQueue.top(); priorityQueue.pop();
            taggingOrder.push_back(subDNode);
        }

        // (5) Perform all tagging by this second ordering, using a continous "active" int vector 
        // to determine how many times nodes must be accounted for
        vector<int> activeCounts(numSubDNodes); for (NodeID leaf : subset) { activeCounts[idToSubID[leaf]]++; }
        vector<pair<NodeID, vector<NodeID>>> coalesceRecords;
        for (SubDNodeID subDNode : taggingOrder) {
            if (subDNode < numLeafNodes) { continue; }

            // Determine all active children, noting that residual nodes may have children outside the sub-DAG
            const auto& nodeSubDChildren = children.at(subIDToID[subDNode]);
            vector<SubDNodeID> activeChildren; activeChildren.reserve(nodeSubDChildren.size());
            for (NodeID nodeChild : nodeSubDChildren) { 
                if (!idToSubID.contains(nodeChild)) { continue; } SubDNodeID subDNodeChild = idToSubID[nodeChild];
                if (activeCounts[subDNodeChild] > 0) { activeCounts[subDNodeChild]--; activeChildren.push_back(subDNodeChild); }
            }

            // If there's only 1 active child, leave it; reverse the active count and continue
            if (activeChildren.size() == 1) { activeCounts[activeChildren[0]]++; continue; }

            // If all children are active, update ourselves with an active count
            if (activeChildren.size() == nodeSubDChildren.size()) { activeCounts[subDNode]++; continue; }

            // If some of the children are active, slate all original IDs for coalescence
            if (activeChildren.size() > 1) {
                vector<NodeID> coalesceChildren; coalesceChildren.reserve(activeChildren.size());
                for (SubDNodeID subDNodeChild : activeChildren) { coalesceChildren.push_back(subIDToID[subDNodeChild]); }
                coalesceRecords.emplace_back(subIDToID[subDNode], move(coalesceChildren)); }
        }

        // (6) Alter the original graph by directing the subset ID to a node linking to every coalesced node and every 
        // remaining active node, or, by default, just to the single node in this list if only one exists,
        // and update all subst mappings, subset counts, and subset recencies
        vector<NodeID> linkedNodes; linkedNodes.reserve(coalesceRecords.size() + numSubDNodes);
        for (const auto& [node, coalesceChildren] : coalesceRecords) { linkedNodes.push_back(coalesce(node, coalesceChildren)); }
        for (SubDNodeID subDNode = 0; subDNode < numSubDNodes; subDNode++) { 
            while (activeCounts[subDNode] > 0) { activeCounts[subDNode]--; linkedNodes.push_back(subIDToID[subDNode]); }}
        NodeID subsetNode = linkedNodes[0];
        if (linkedNodes.size() > 1) {
            int totalSize = 0; for (NodeID node : linkedNodes) { totalSize += sizes.at(node); }
            subsetNode = addNode(totalSize); connect(subsetNode, linkedNodes); }
        subsetMapping[subsetID] = subsetNode; subCounts[subsetNode]++; 
        propRecentSubset(subsetID, subsetNode);
    }

    // A function to remove a subset by deleting the subset mapping and iteratively 
    // deleting / propagating deletion to all downstream non-leaf, non-subset-mapped source nodes,
    // returning the subset node ID and mappings of deleted nodes' children for later reconstruction
    pair<NodeID, vector<pair<NodeID, vector<NodeID>>>> removeSubset(SubsetID subsetID) {
        NodeID subsetNode = subsetMapping[subsetID]; if (subsetNode == -1) { return {-1, {}}; }
        subsetMapping.erase(subsetID); subCounts[subsetNode]--;

        // Delete and propagate the deletion of all non-leaf, non-subset-mapped source nodes downstream of the subset node
        vector<pair<NodeID, vector<NodeID>>> deletedNodesChildren;
        deque<NodeID> fifoQueue = {subsetNode};
        while (!fifoQueue.empty()) {
            NodeID node = fifoQueue.front(); fifoQueue.pop_front();
            if (isLeaf(node) || parents[node].size() > 0 || subCounts[node] > 0 ) { continue; }
            vector<NodeID> deletedNodeChildren = deleteSourceNode(node);
            fifoQueue.insert(fifoQueue.end(), deletedNodeChildren.begin(), deletedNodeChildren.end());
            deletedNodesChildren.emplace_back(node, move(deletedNodeChildren));
        }
        return {subsetNode, deletedNodesChildren};
    }

    // A function to recursively determine the leafset of a node and its descendants, used to determine subsets
    void fillMapping(map<NodeID, vector<int>>& nodeSubsets, NodeID node) const {
        if (nodeSubsets.contains(node)) { return; }
        if (isLeaf(node)) { nodeSubsets[node] = {node}; return; }
        for (NodeID nodeChild : children.at(node)) { 
            fillMapping(nodeSubsets, nodeChild); 
            addVector(nodeSubsets[node], nodeSubsets.at(nodeChild)); }
    }

    // A function to get and return a set of requested subsets by recursive leafset fill
    map<SubsetID, vector<int>> getSubsets(const vector<SubsetID>& requestedSubsetIDs) const {
        map<NodeID, vector<int>> nodeSubsets; map<SubsetID, vector<int>> requestedSubsets;
        for (SubsetID subsetID : requestedSubsetIDs) {
            NodeID subsetNode = subsetMapping.at(subsetID); 
            if (subsetNode == -1) { requestedSubsets[subsetID] = {}; continue; }
            fillMapping(nodeSubsets, subsetNode); 
            requestedSubsets[subsetID] = nodeSubsets[subsetNode]; }
        return requestedSubsets;
    }
};
