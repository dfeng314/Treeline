
// Import basic algorithms
#pragma once
#include <algorithm>
#include <deque>
#include <functional>
#include <memory_resource>
#include <queue>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;

// Rename types for readability
using NodeID = int; using SubDNodeID = int; using MultisetID = int;

// A helper function to efficiently allocate the contents of one vector into the end of another
template <typename Deposit, typename ToAdd>
void addVector(Deposit& deposit, const ToAdd& toAdd) {
    deposit.reserve(deposit.size() + toAdd.size());
    deposit.insert(deposit.end(), toAdd.begin(), toAdd.end()); }

// A helper function to efficiently get a map value, or -1 if the key does not exist
int getWithDefault(const pmr::unordered_map<int, int>& mapping, int key) {
    auto it = mapping.find(key); return (it != mapping.end()) ? it->second : -1; }

// A function to calculate the default rank of a node from its overlap with the multiset and multiset recency
long long defaultRankFunction(int overlap, int multisetSize, MultisetID recMultisetID, MultisetID curMultisetID) { return overlap; }

// A basic structure that bundles all of a node's information with PMR vector management
struct NodeInfo {
    using allocator_type = pmr::polymorphic_allocator<NodeID>;
    pmr::vector<NodeID> parents;
    pmr::vector<NodeID> children;
    int multisetCount = 0; MultisetID recMultiset = -1;

    // A constructor that automatically propagates the containing PMR to internal vectors
    explicit NodeInfo(const allocator_type& alloc): parents(alloc), children(alloc) {}
};

/* A Treeline object is a data structure that efficiently compresses non-random, overlapping multisets of n 
    elements using an internal DAG, such that each node induces a downstream tree with a leafset of recorded 
    elements. It supports (1) recording multisets, (2) removing multisets, and (3) getting multisets.
*/
class Treeline {
public:

    /* A Treeline object records a polymorphic memory resource for internal allocation efficiency,
        the number of element leaf nodes (n), 
        the ID of the next node to be allocated (nextNode),
        a mapping from multisets to nodes, and
        node information (nodeInfos)
    */
    pmr::memory_resource* resource;
    int n, nextNode;
    pmr::unordered_map<MultisetID, NodeID> multisetMapping;
    pmr::unordered_map<NodeID, NodeInfo> nodeInfos;

    // A function to add a node to the DAG
    NodeID addNode() { NodeID nodeID = nextNode++; nodeInfos.try_emplace(nodeID); return nodeID; }
    
    // The constructor, by which we set an overseeing PMR resource and trivially add n leaf nodes
    Treeline(int n, 
        pmr::memory_resource* resource = pmr::get_default_resource()): resource(resource), 
        n(n), nextNode(0), multisetMapping(resource), nodeInfos(resource) {
        for (NodeID leaf = 0; leaf < n; leaf++) { addNode(); } }

    // A function to add a node with specific forced ID and children to the DAG,
    // generally used for minimal Treeline reconstitution from saved output
    void addNode(NodeID nodeID, span<const NodeID> nodeChildren) {
        NodeInfo& nodeInfo = nodeInfos[nodeID];
        nodeInfo.children.assign(nodeChildren.begin(), nodeChildren.end()); }

    // A function to remove a source node from the DAG and return its children
    pmr::vector<NodeID> removeSourceNode(NodeID node) {
        auto it = nodeInfos.find(node); pmr::vector<NodeID> nodeChildren = move(it->second.children);
        for (NodeID nodeChild : nodeChildren) { erase(nodeInfos.at(nodeChild).parents, node); }
        nodeInfos.erase(it);
        return nodeChildren; }

    // A function to eliminate a node by reconnecting each of its parents directly to its children,
    // Used solely in the relatively-explicit removal process of small-biclique "reduce" operations
    void eliminateNode(NodeID node) {
        NodeInfo& nodeInfo = nodeInfos.at(node);
        pmr::vector<NodeID> nodeChildren = move(nodeInfo.children), nodeParents = move(nodeInfo.parents);
        for (NodeID nodeChild : nodeChildren) {
            auto& childParents = nodeInfos.at(nodeChild).parents; childParents.erase(find(childParents.begin(), childParents.end(), node)); }
        for (NodeID nodeParent : nodeParents) {
            auto& parentChildren = nodeInfos.at(nodeParent).children; parentChildren.erase(find(parentChildren.begin(), parentChildren.end(), node));
            addVector(parentChildren, nodeChildren);
            for (NodeID nodeChild : nodeChildren) { nodeInfos.at(nodeChild).parents.push_back(nodeParent); }}}

    // A function to connect a node with a set of children 
    void connect(NodeID node, span<const NodeID> nodeChildren) {
        addVector(nodeInfos[node].children, nodeChildren);
        for (NodeID nodeChild : nodeChildren) { nodeInfos[nodeChild].parents.push_back(node); } }

    // A function to disconnect a node from a vector of children
    void disconnect(NodeID node, span<const NodeID> nodeChildren) {

        // Remove the node from each node child's parent list, additionally recording the number of each child
        pmr::unordered_map<NodeID, int> nodeChildrenCounts(resource);
        for (NodeID nodeChild : nodeChildren) {
            nodeChildrenCounts[nodeChild]++;
            auto it = find(nodeInfos[nodeChild].parents.begin(), nodeInfos[nodeChild].parents.end(), node);
            nodeInfos[nodeChild].parents.erase(it); }

        // Iterate over the node's children list, removing all children according to their requested counts
        nodeInfos[node].children.erase(
            remove_if(nodeInfos[node].children.begin(), nodeInfos[node].children.end(), [&nodeChildrenCounts](NodeID nodeChild) { 
                int nodeChildrenCount = getWithDefault(nodeChildrenCounts, nodeChild); if (nodeChildrenCount < 1) { return false; }
                nodeChildrenCounts[nodeChild]--; return true; }),
            nodeInfos[node].children.end()); }

    // A function to create and return a new coalesce node between a node and some children
    NodeID coalesce(NodeID node, span<const NodeID> nodeChildren) {
        NodeID coalNode = addNode();
        disconnect(node, nodeChildren);
        connect(node, span<const NodeID>(&coalNode, 1)); connect(coalNode, nodeChildren);
        return coalNode; }

    // A function to check if a node is an element leaf
    bool isLeaf(NodeID node) const { return node < n; }

    // A function to determine the total number of nodes and edges in the DAG
    pair<int, int> size() const {
        int numNodes = 0, numEdges = 0;
        for (const auto& [node, nodeInfo] : nodeInfos) { numNodes++; numEdges += nodeInfo.children.size(); }
        return {numNodes, numEdges}; }

    /* The critical function to record a multiset of elements in the Treeline:
        (1) Get a initial topological ordering from multiset's element leaves 
        (2) Leverage this ordering to compute overlaps and subsequent node ranks
        (3) Leverage this ordering, backwards, to compute maximum ancestor ranks
        (4) Compute a second topological ordering of the sub-DAG, secondarily ordered by max ancestor rank, 
        (5) Iterate forwards through this second ordering to tag active nodes and determine coalescence, and
        (6) Alter the original graph, recording the node mapping to the given multiset ID
    */
    void recordMultiset(MultisetID multisetID, span<const int> multiset, const function<long long(int, int, MultisetID, MultisetID)>& rankFunction = defaultRankFunction) {
        if (multiset.empty()) { multisetMapping[multisetID] = -1; return; }

        // (1) Get a topological ordering from the multiset elements, additionally recording "residual" nodes: those
        // reachable from the start but whose children were not all considered, inducing DAG / sub-DAG node ID bijections,
        // allocating simple memory, as references when possible, to the Treeline PMR (NOTE: to extend Treeline to   
        // multiset/unphased use, the only current missing logic is ensuring that the queue tracks one leaf at most / 
        // counts leaf nodes correctly; all other logic (e.g. active tracking) is largely generalized)
        pmr::deque<NodeID> fifoQueue(multiset.begin(), multiset.end(), resource);
        pmr::vector<NodeID> subIDToID(resource), residuals(resource);
        pmr::vector<reference_wrapper<NodeInfo>> subIDToNodeInfo(resource);
        pmr::unordered_map<NodeID, int> childrenConsideredCount(resource);

        // Examine each queued node's parents and note that one additional child of the parent has been considered
        while(!fifoQueue.empty()) {
            NodeID node = fifoQueue.front(); NodeInfo& nodeInfo = nodeInfos.at(node);
            subIDToID.push_back(node); subIDToNodeInfo.push_back(nodeInfo);
            fifoQueue.pop_front();
            for (NodeID nodeParent : nodeInfo.parents) {
                childrenConsideredCount[nodeParent]++;

                // If the parent's children have now all been considered, queue them for the ordering
                if (childrenConsideredCount[nodeParent] == nodeInfos.at(nodeParent).children.size()) {
                    fifoQueue.push_back(nodeParent); }}}

        // Determine residuals as remaining nodes with unconsidered children, track all node information and counts, and derive bijections
        for (const auto& [node, consideredChildCount] : childrenConsideredCount) {
            if (consideredChildCount < nodeInfos.at(node).children.size()) { residuals.push_back(node); }}
        const int multisetSize = multiset.size(); const int numLeafNodes = multiset.size(); 
        const int numSubDNonResiduals = subIDToID.size(); 
        addVector(subIDToID, residuals);  for (const NodeID residual : residuals) { subIDToNodeInfo.push_back(nodeInfos.at(residual)); }
        const int numSubDNodes = subIDToID.size();
        pmr::unordered_map<NodeID, SubDNodeID> idToSubID(resource); for (SubDNodeID subDNode = 0; subDNode < numSubDNodes; subDNode++) { idToSubID[subIDToID[subDNode]] = subDNode; }

        // (2) Calculate overlaps and ranks via ordering iteration, also saving active counts from intermediate computation
        pmr::vector<int> overlaps(numSubDNodes, resource); for (NodeID leaf : multiset) { overlaps[idToSubID[leaf]]++; }
        pmr::vector<int> activeCounts(overlaps, resource);
        for (SubDNodeID subDNode = 0; subDNode < numSubDNonResiduals; subDNode++) {
            for (NodeID nodeParent : subIDToNodeInfo[subDNode].get().parents) {
                overlaps[idToSubID[nodeParent]] += overlaps[subDNode]; }}
        pmr::vector<long long> maxRanks(numSubDNodes, resource);
        for (SubDNodeID subDNode = 0; subDNode < numSubDNodes; subDNode++) {
            maxRanks[subDNode] = rankFunction(overlaps[subDNode], multisetSize, subIDToNodeInfo[subDNode].get().recMultiset, multisetID); }

        // (3) Calculate the ancestor's maximum rank per-node via backwards iteration, only considering 
        // non-residual nodes (we again only require parent consideration)
        for (SubDNodeID subDNode = numSubDNonResiduals - 1; subDNode >= 0; subDNode--) {
            for (NodeID nodeParent : subIDToNodeInfo[subDNode].get().parents) {
                maxRanks[subDNode] = max(maxRanks[subDNode], maxRanks[idToSubID[nodeParent]]); }}

        // (4) Compute the second topological ordering on this sub-DAG tiebroken by max ancestor rank (excluding leaves, which trivially
        // precede the ordering). Set up a PMR-backed priority queue initialized with leaf nodes, and for each node note that all parents have been considered,
        // recording the parent if all children have been considered (only non-residual nodes will be checked by this queue)        
        pmr::vector<SubDNodeID> taggingOrder(resource); taggingOrder.reserve(numSubDNodes - numLeafNodes);
        pmr::vector<SubDNodeID> numSubDChildrenConsidered(numSubDNodes, resource);
        priority_queue<pair<long long, SubDNodeID>, pmr::vector<pair<long long, SubDNodeID>>> priorityQueue(resource);
        for (SubDNodeID subDLeaf = 0; subDLeaf < numLeafNodes; subDLeaf++) { priorityQueue.push({maxRanks[subDLeaf], subDLeaf}); }
        while (!priorityQueue.empty()) {
            auto [maxRank, subDNode] = priorityQueue.top(); priorityQueue.pop();
            if (subDNode >= numLeafNodes) { taggingOrder.push_back(subDNode); }
            for (NodeID nodeParent : subIDToNodeInfo[subDNode].get().parents) {
                SubDNodeID subDNodeParent = idToSubID[nodeParent];
                numSubDChildrenConsidered[subDNodeParent]++;
                if (numSubDChildrenConsidered[subDNodeParent] == subIDToNodeInfo[subDNodeParent].get().children.size()) {
                    priorityQueue.push({maxRanks[subDNodeParent], subDNodeParent}); }}}

        // Manually add residual nodes back into the ordering, leveraging the queue for tiebreaking
        for (SubDNodeID subDResidualNode = numSubDNonResiduals; subDResidualNode < numSubDNodes; subDResidualNode++) { priorityQueue.push({maxRanks[subDResidualNode], subDResidualNode}); }
        while (!priorityQueue.empty()) {
            auto [maxRank, subDNode] = priorityQueue.top(); priorityQueue.pop();
            taggingOrder.push_back(subDNode); }

        // (5) Tag active nodes and determine coalescence by this second ordering, updating nodes' last multiset IDs simultaneously
        pmr::vector<pair<NodeID, pmr::vector<NodeID>>> coalesceRecords(resource);
        for (NodeID leaf : multiset) { nodeInfos.at(leaf).recMultiset = multisetID; }
        for (SubDNodeID subDNode : taggingOrder) {

            // Determine all active children of each node in the ordering
            const auto& nodeSubDChildren = subIDToNodeInfo[subDNode].get().children;
            pmr::vector<SubDNodeID> activeChildren(resource); activeChildren.reserve(nodeSubDChildren.size());
            for (NodeID nodeChild : nodeSubDChildren) {
                SubDNodeID subDNodeChild = getWithDefault(idToSubID, nodeChild); if (subDNodeChild == -1) { continue; }
                if (activeCounts[subDNodeChild] > 0) { activeCounts[subDNodeChild]--; activeChildren.push_back(subDNodeChild); }}

            // If there's only 1 active child, reverse the active count and continue (we aren't using the considered node)
            if (activeChildren.size() == 1) { activeCounts[activeChildren[0]]++; continue; }

            // If all children are active, update ourselves with an active count and last used ID; this node will be used
            if (activeChildren.size() == nodeSubDChildren.size()) {
                subIDToNodeInfo[subDNode].get().recMultiset = multisetID;
                activeCounts[subDNode]++;
                continue; }

            // If some of the children are active, slate all original IDs for coalescence
            if (activeChildren.size() > 1) {
                pmr::vector<NodeID> coalesceChildren(resource); coalesceChildren.reserve(activeChildren.size());
                for (SubDNodeID subDNodeChild : activeChildren) { coalesceChildren.push_back(subIDToID[subDNodeChild]); }
                coalesceRecords.emplace_back(subIDToID[subDNode], move(coalesceChildren)); }
        }

        // (6) Create a node linking to every coalesced (loop 1) and remaining active node (loop2) if more than 1 exists, mapping the multiset ID to this node
        pmr::vector<NodeID> linkedNodes(resource); linkedNodes.reserve(coalesceRecords.size() + numSubDNodes);
        for (const auto& [node, coalesceChildren] : coalesceRecords) { 
            NodeID coalescedNode = coalesce(node, coalesceChildren); nodeInfos.at(coalescedNode).recMultiset = multisetID;
            linkedNodes.push_back(coalescedNode); }
        for (SubDNodeID subDNode = 0; subDNode < numSubDNodes; subDNode++) { 
            while (activeCounts[subDNode] > 0) { activeCounts[subDNode]--; linkedNodes.push_back(subIDToID[subDNode]); }}
        NodeID multisetNode = linkedNodes[0]; 
        if (linkedNodes.size() > 1) { multisetNode = addNode(); connect(multisetNode, linkedNodes); nodeInfos.at(multisetNode).recMultiset = multisetID; }
        multisetMapping[multisetID] = multisetNode; nodeInfos.at(multisetNode).multisetCount++;
    }

    // A function to remove a multiset by deleting the multiset mapping and iteratively 
    // deleting / propagating deletion to all otherwise unused downstream non-leaf nodes,
    // returning the multiset node ID and the PMR-backed removed nodes' children
    pair<NodeID, pmr::vector<pair<NodeID, pmr::vector<NodeID>>>> removeMultiset(MultisetID multisetID) {
        NodeID multisetNode = multisetMapping[multisetID]; if (multisetNode == -1) { return {-1, pmr::vector<pair<NodeID, pmr::vector<NodeID>>>(resource)}; }
        multisetMapping.erase(multisetID); nodeInfos.at(multisetNode).multisetCount--;

        // Propagate the deletion of nodes that are internal, non-multiset-mapped, and have no parents (We could equivalently
        // check that nodes are not used by an alternate, more recent multiset, removing the need for multiset counts altogether, 
        // but this would restrict deletions to the oldest remaining multiset (effectively a data structure pop operation), 
        // which is sufficient in SNP compression but less generally flexible as a data structure)
        pmr::vector<pair<NodeID, pmr::vector<NodeID>>> removedNodesChildren(resource); pmr::deque<NodeID> fifoQueue({multisetNode}, resource);
        while (!fifoQueue.empty()) {
            NodeID node = fifoQueue.front(); fifoQueue.pop_front(); NodeInfo& nodeInfo = nodeInfos.at(node);
            if (isLeaf(node) || nodeInfo.parents.size() > 0 || nodeInfo.multisetCount > 0) { continue; }
            pmr::vector<NodeID> removedNodeChildren = removeSourceNode(node);
            fifoQueue.insert(fifoQueue.end(), removedNodeChildren.begin(), removedNodeChildren.end());
            removedNodesChildren.emplace_back(node, move(removedNodeChildren));
        }
        return {multisetNode, move(removedNodesChildren)};
    }

    // A function to recursively determine the leafset of a node and its descendants, used to re-derive multisets
    void fillMapping(pmr::unordered_map<NodeID, pmr::vector<int>>& nodeMultisets, NodeID node) const {
        if (nodeMultisets.contains(node)) { return; }
        if (isLeaf(node)) { nodeMultisets[node] = {node}; return; }
        for (NodeID nodeChild : nodeInfos.at(node).children) { 
            fillMapping(nodeMultisets, nodeChild); 
            addVector(nodeMultisets[node], nodeMultisets.at(nodeChild)); }}

    // A function to get and return a set of requested multisets by recursive leafset fill
    pmr::unordered_map<MultisetID, pmr::vector<int>> getMultisets(span<const MultisetID> requestedMultisetIDs) const {
        pmr::unordered_map<NodeID, pmr::vector<int>> nodeMultisets(resource); pmr::unordered_map<MultisetID, pmr::vector<int>> requestedMultisets(resource);
        for (MultisetID multisetID : requestedMultisetIDs) {
            NodeID multisetNode = multisetMapping.at(multisetID); 
            if (multisetNode == -1) { requestedMultisets[multisetID] = {}; continue; }
            fillMapping(nodeMultisets, multisetNode); 
            requestedMultisets[multisetID] = nodeMultisets[multisetNode]; }
        return requestedMultisets;
    }
};
