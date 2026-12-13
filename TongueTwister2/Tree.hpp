#ifndef Tree_hpp
#define Tree_hpp

#include <map>
#include <string>
#include <vector>
class Node;
class RandomVariable;
typedef std::map<std::pair<std::string,std::string>,double> dMap;



/* A tree is stored rooted at one of its tips. The root node is that tip: it
   is a leaf (it has a name and a row in the alignment), it has no ancestor,
   and it has one descendant. Every other tip has no descendants, and every
   interior node has two. With n tips the tree has 2n-2 nodes and 2n-3
   branches, and the length of a branch is held by the node below it, so
   every node but the root holds one branch length. No branch is divided
   by the root.

   The full tree is rooted at the outgroup. The tree for a word that lacks
   some of the taxa is rooted at its taxon with the smallest index (see
   ParameterTree::makeSubtree).

   The two descendants of an interior node are kept in a standard order:
   the first is the one with the smaller leaf index below it. This order,
   and so the post-order sequence, depends only on the topology and on the
   root. The TKF91 likelihood of a column-ordered alignment depends on both
   (LikelihoodCalculator), so they must not depend on how the tree was
   built or on the moves made on it. */
class Tree {

    friend class ParameterTree;

    public:
                                    Tree(void) = delete;
                                    Tree(Tree& t);
                                    Tree(RandomVariable* rng, std::string newickString, std::vector<std::string>& canonicalTaxonList, double lambda, double maxBrlen, int outgroupIdx = 0);
                                   ~Tree(void);
        Tree&                       operator=(Tree& t);
        const std::vector<Node*>&   getPostOrder(void) const { return postOrder; }
        Node*                       getLeafIndexed(size_t idx);
        Node*                       getLeafNamed(const char* n);
        size_t                      getNumNodes(void) { return nodes.size(); }
        size_t                      getNumTaxa(void) { return numTaxa; }
        Node*                       getRoot(void) { return root; }
        bool                        isBinary(void);
        dMap                        pairwiseDistances(void);
        void                        rerootAtLeaf(Node* newRoot);
        void                        print(void);
        void                        print(std::string header); 
        void                        setAllFlags(bool tf);
        void                        setRoot(Node* p) { root = p; }
        
    private:
        Node*                       addNode(void);
        void                        clone(Tree& t);
        void                        deleteAllNodes(void);
        void                        initializeDownPassSequence(void);
        int                         orderDescendants(Node* p);
        void                        removeUnconnectedNodes(void);
        void                        listNodes(Node* p, size_t indent);
        void                        passDown(Node* p);
        void                        tokenizeTreeString(std::string& newickString, std::vector<std::string>& tokens);
        Node*                       root;
        size_t                      numTaxa;
        std::vector<Node*>          postOrder;      // traversal order - accessed frequently
        std::vector<Node*>          nodes;          // all nodes - accessed less often
};

#endif
