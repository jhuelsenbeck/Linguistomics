#include <iomanip>
#include <iostream>
#include <set>
#include "BitMask.hpp"
#include "Msg.hpp"
#include "Node.hpp"
#include "NodeFactory.hpp"
#include "Probability.hpp"
#include "RandomVariable.hpp"
#include "Tree.hpp"



Tree::Tree(Tree& t) {

    clone(t);
}

Tree::Tree(RandomVariable* rng, std::string newickString, std::vector<std::string>& canonicalTaxonList, double lambda, double maxBrlen, int outgroupIdx) {

    // read the tree file
    root = nullptr;
    numTaxa = 0;

    // tokenize the Newick string
    std::vector<std::string> tokens;
    tokenizeTreeString(newickString, tokens);
    
    bool readingBrlen = false;
    Node* p = nullptr;
    int numOutgroups = 0;
    for (size_t i=0; i<tokens.size(); i++)
        {
        std::string token = tokens[i];
        if (token == "(")
            {
            if (p == nullptr)
                {
                Node* newNode = addNode();
                p = newNode;
                root = newNode;
                }
            else
                {
                Node* newNode = addNode();
                p->addDescendant(newNode);
                newNode->setAncestor(p);
                p = newNode;
                }
            readingBrlen = false;
            }
        else if (token == ")" || token == ",")
            {
            if (p->getAncestor() != nullptr)
                p = p->getAncestor();
            readingBrlen = false;
            }
        else if (token == ";")
            {
            readingBrlen = false;
            }
        else if (token == ":")
            {
            readingBrlen = true;
            }
        else
            {
            if (readingBrlen == false)
                {
                // the index of a taxon is its position in the list of taxa
                int n = 0;
                for (const std::string& s : canonicalTaxonList)
                    {
                    if (s == token)
                        break;
                    n++;
                    }
                if (n == (int)canonicalTaxonList.size())
                    Msg::error("The taxon \"" + token + "\" of the tree is not in the list of taxa");
                for (Node* q : nodes)
                    {
                    if (q->getIsLeaf() == true && q->getIndex() == n)
                        Msg::error("The taxon \"" + token + "\" is in the tree more than once");
                    }
                if (p == nullptr)
                    Msg::error("Expecting the tree to begin with a parenthesis");
                                   
                Node* newNode = addNode();
                p->addDescendant(newNode);
                newNode->setAncestor(p);
                newNode->setName(token.c_str());
                newNode->setIsLeaf(true);
                newNode->setIndex(n);
                if (n == outgroupIdx)
                    {
                    newNode->setIsOutgroup(true);
                    numOutgroups++;
                    }
                p = newNode;
                numTaxa++;
                }
            else
                {
                double brlen = std::stod(token);
                p->setBranchLength(brlen);
                }
            readingBrlen = false;
            }
        }

    // check that we have a single outgroup specified
    if (numOutgroups != 1)
        Msg::error("Expected one outgroup language");
    if (numTaxa < 2)
        Msg::error("Expected at least two taxa in the tree");
    if (numTaxa != canonicalTaxonList.size())
        Msg::error("The tree has " + std::to_string(numTaxa) + " taxa but the list of taxa has " + std::to_string(canonicalTaxonList.size()));
        
    // The Newick string describes a rooted tree in which every interior
    // node, the root included, has two descendants.
    for (Node* p : nodes)
        {
        if (p->getIsLeaf() == false && p->numDescendants() != 2)
            Msg::error("Expecting two descendants for every interior node of the tree");
        }
        
    // Root the tree at the outgroup tip. The root of the Newick string is
    // taken out of the tree: the two branches that met there become one.
    rerootAtLeaf( getLeafIndexed((size_t)outgroupIdx) );
    removeUnconnectedNodes();
        
    // initialize down pass sequence (this also orders the descendants of
    // every node and indexes the interior nodes)
    initializeDownPassSequence();
        
    // initialize branch lengths from exponential(lambda) distribution;
    // every node but the root holds the length of the branch above it
    for (Node* p : postOrder)
        {
        if (p != root)
            {
            double v = 0.0;
            do {
                v = Probability::Exponential::rv(rng, lambda);
            } while (v > maxBrlen);
            p->setBranchLength(v);
            }
        else
            p->setBranchLength(0.0);
        }
}

Tree::~Tree(void) {

    deleteAllNodes();
}

Tree& Tree::operator=(Tree& t) {

    if (this != &t)
        clone(t);
    return *this;
}

Node* Tree::addNode(void) {

    NodeFactory& nf = NodeFactory::nodeFactory();
    Node* newNode = nf.getNode();
    newNode->setOffset( (int)nodes.size() );
    nodes.push_back(newNode);
    return newNode;
}

void Tree::clone(Tree& t) {

    // copy some instance variables
    numTaxa = t.numTaxa;
    
    // make certain we have the saame number of nodes in each tree
    if (nodes.size() != t.nodes.size())
        {
        deleteAllNodes();
        for (size_t i=0; i<t.nodes.size(); i++)
            addNode();
        }

    // copy the nodes
    root = nodes[t.root->getOffset()];
    for (size_t i=0; i<t.nodes.size(); i++)
        {
        Node* pLft = nodes[i];
        Node* pRht = t.nodes[i];
        
        pLft->setIndex( pRht->getIndex() );
        pLft->setIsLeaf( pRht->getIsLeaf() );
        pLft->setIsOutgroup( pRht->getIsOutgroup() );
        pLft->setName( pRht->getName() );
        pLft->setBranchLength( pRht->getBranchLength() );
        
        if (pRht->getAncestor() != nullptr)
            pLft->setAncestor( nodes[pRht->getAncestor()->getOffset()] );
        else
            pLft->setAncestor(nullptr);
            
        pLft->removeDescendants();
        for (size_t j=0; j<pRht->numDescendants(); j++)
            {
            Node* rightDesc = pRht->getDescendant(j);
            pLft->addDescendant( nodes[rightDesc->getOffset()] );
            }
        }
            
    // copy the down pass sequence
    postOrder.clear();
    for (size_t i=0; i<t.postOrder.size(); i++)
        postOrder.push_back( nodes[t.postOrder[i]->getOffset()] );
}

void Tree::deleteAllNodes(void) {

    NodeFactory& nf = NodeFactory::nodeFactory();
    for (Node* p : nodes)
        nf.returnToPool(p);
    nodes.clear();
}

Node* Tree::getLeafIndexed(size_t idx) {

    for (size_t i=0; i<nodes.size(); i++)
        {
        if ((size_t)nodes[i]->getIndex() == idx)
            {
            if (nodes[i]->getIsLeaf() == true)
                return nodes[i];
            }
        }
    return nullptr;
}

Node* Tree::getLeafNamed(const char* n) {

    for (Node* p : nodes)
        {
        if (p->getIsLeaf() == true)
            {
            if (strcmp(n, p->getName()) == 0)
                return p;
            }
        }
    return nullptr;
}

void Tree::initializeDownPassSequence(void) {

    // put the descendants of every node in their standard order first, so
    // that the post-order sequence depends only on the topology and the root
    orderDescendants(root);

    postOrder.clear();
    passDown(root);
    int idx = (int)numTaxa;
    for (Node* p : postOrder)
        {
        if (p->getIsLeaf() == false)
            p->setIndex(idx++);
        }
}

/* Put the two descendants of every interior node at or below p in their
   standard order: the first descendant is the one with the smaller leaf
   index below it. Returns the smallest leaf index at or below p. */
int Tree::orderDescendants(Node* p) {

    int smallest = (p->getIsLeaf() == true) ? p->getIndex() : -1;
    int smallestBelow[2] = { -1, -1 };
    size_t nd = p->numDescendants();
    for (size_t i=0; i<nd; i++)
        {
        smallestBelow[i] = orderDescendants( p->getDescendant(i) );
        if (smallest < 0 || smallestBelow[i] < smallest)
            smallest = smallestBelow[i];
        }
    if (nd == 2 && smallestBelow[0] > smallestBelow[1])
        p->swapDescendants();
    return smallest;
}

bool Tree::isBinary(void) {

    // the root is a tip with one descendant (none in a tree of one taxon);
    // every other node has no descendants or two
    for (Node* p : postOrder)
        {
        size_t nd = p->numDescendants();
        if (p == root)
            {
            if (nd > 1)
                return false;
            }
        else if (!(nd == 0 || nd == 2))
            return false;
        }
    return true;
}

void Tree::listNodes(Node* p, size_t indent) {

    if (p != nullptr)
        {
        std::cout << "  ";
        for (size_t i=0; i<indent; i++)
            std::cout << " ";
        std::cout << p->getIndex() << " ";
        std::cout << "( ";
        if (p->getAncestor() != nullptr)
            std::cout << "a_" << p->getAncestor()->getIndex() << " ";
        else
        std::cout << "a_NULL ";
        for (size_t i=0; i<p->numDescendants(); i++)
            {
            Node* n = p->getDescendant(i);
            std::cout << n->getIndex() << " ";
            }
        std::cout << ") " << std::fixed << std::setprecision(5) << p->getBranchLength() << " ";
    
        if (p->getIsLeaf() == true)
            std::cout << " (" << p->getName() << ")";
            
        if (p == root)
            std::cout << " <- Root";
            
        std::cout << std::endl;

        for (size_t i=0; i<p->numDescendants(); i++)
            {
            Node* n = p->getDescendant(i);
            listNodes( n, indent+3 );
            }
        }
}

dMap Tree::pairwiseDistances(void) {

    // get list of taxa
    std::vector<std::string> taxonList;
    for (Node* p : postOrder)
        {
        if (p->getIsLeaf() == true)
            taxonList.push_back(std::string(p->getName()));
        }

    // enter taxon pairs as keys
    dMap distances;
    for (size_t i=0; i<taxonList.size(); i++)
        {
        for (size_t j=i+1; j<taxonList.size(); j++)
            {
            std::pair<std::string,std::string> key;
            if (taxonList[i] <taxonList[j])
                {
                key.first = taxonList[i];
                key.second = taxonList[j];
                }
            else 
                {
                key.first = taxonList[j];
                key.second = taxonList[i];
                }
            distances.insert( std::make_pair(key, 0.0) );
            }
        }

    // calculate the distances
    for (dMap::iterator it = distances.begin(); it != distances.end(); it++)
        {
        Node* p1 = getLeafNamed(it->first.first.c_str());
        Node* p2 = getLeafNamed(it->first.second.c_str());
        if (p1 == nullptr || p2 == nullptr)
            Msg::error("Could not find nodes for tip taxa");
            
        setAllFlags(false);
        Node* q = p1;
        do {
            q->setFlag(true);
            q = q->getAncestor();
            } while(q != nullptr);
        q = p2;
        do {
            if (q->getFlag() == true)
                q->setFlag(false);
            else
                q->setFlag(true);
            q = q->getAncestor();
            } while(q != nullptr);
        
        double sum = 0.0;
        for (Node* p : postOrder)
            {
            if (p->getFlag() == true)
                sum += p->getBranchLength();
            }
        it->second = sum;
        }
        
#   if 0
    std::cout << "Taxa: ";
    for (std::string& s : taxonList)
        std::cout << s << " ";
    std::cout << std::endl;
    for (auto [key,val] : distances)
        std::cout << "   " << key.first << "-" << key.second << ": " << val << std::endl;
#   endif
    
    return distances;
}

void Tree::passDown(Node* p) {

    if (p != nullptr)
        {
        for (size_t i=0; i<p->numDescendants(); i++)
            passDown( p->getDescendant(i) );
        postOrder.push_back(p);
        }
}

void Tree::print(void) {

    std::cout << "     Num. Tips  = " << numTaxa << std::endl;
    std::cout << "     Num. Nodes = " << getNumNodes() << std::endl;
    listNodes(root, 3);
    std::cout << "     DPS: ";
    for (size_t i=0; i<postOrder.size(); i++)
        std::cout << postOrder[i]->getIndex() << " ";
    std::cout << std::endl << std::endl;
}

void Tree::print(std::string header) {

    std::cout << header << std::endl;
    print();
}

/* Take out of the node list every node that is not connected to the root,
   return it to the node factory, and renumber the offsets of the rest. */
void Tree::removeUnconnectedNodes(void) {

    setAllFlags(false);
    std::vector<Node*> stack;
    stack.push_back(root);
    while (stack.empty() == false)
        {
        Node* p = stack.back();
        stack.pop_back();
        p->setFlag(true);
        for (size_t i=0; i<p->numDescendants(); i++)
            stack.push_back( p->getDescendant(i) );
        }
        
    NodeFactory& nf = NodeFactory::nodeFactory();
    std::vector<Node*> connected;
    for (Node* p : nodes)
        {
        if (p->getFlag() == true)
            {
            p->setOffset( (int)connected.size() );
            connected.push_back(p);
            }
        else
            nf.returnToPool(p);
        }
    nodes = connected;
    setAllFlags(false);
}

/* Root the tree at the tip newRoot. The topology and the branch lengths of
   the unrooted tree do not change. Along the path from the new root to the
   old one, every branch changes direction, so its length moves to the node
   at its other end.

   If the old root was a tip, it becomes an ordinary tip. If it was an
   interior node with two descendants (as in a tree just read from a Newick
   string), it is left with one descendant; it is then taken out of the
   tree and its two branches become one. The node itself stays in the node
   list, unconnected. The caller must call initializeDownPassSequence()
   afterwards. */
void Tree::rerootAtLeaf(Node* newRoot) {

    if (newRoot == nullptr || newRoot->getIsLeaf() == false)
        Msg::error("Can only root the tree at a tip");
    if (newRoot == root)
        return;
        
    // the path from the new root up to the old root
    std::vector<Node*> path;
    for (Node* q = newRoot; q != nullptr; q = q->getAncestor())
        path.push_back(q);
    Node* oldRoot = path.back();
    if (oldRoot != root)
        Msg::error("The tip to root the tree at is not connected to the root");
        
    // the length of the branch between path[i] and path[i+1]
    std::vector<double> lengths(path.size()-1);
    for (size_t i=0; i+1<path.size(); i++)
        lengths[i] = path[i]->getBranchLength();
        
    // reverse the direction of every branch on the path
    for (size_t i=0; i+1<path.size(); i++)
        path[i+1]->removeDescendant(path[i]);
    for (size_t i=0; i+1<path.size(); i++)
        {
        path[i]->addDescendant(path[i+1]);
        path[i+1]->setAncestor(path[i]);
        path[i+1]->setBranchLength(lengths[i]);
        }
    newRoot->setAncestor(nullptr);
    newRoot->setBranchLength(0.0);
    root = newRoot;
    
    // an interior node with one descendant is not part of the tree
    if (oldRoot->getIsLeaf() == false && oldRoot->numDescendants() == 1)
        {
        Node* d = oldRoot->getDescendant(0);
        Node* a = oldRoot->getAncestor();
        a->removeDescendant(oldRoot);
        a->addDescendant(d);
        d->setAncestor(a);
        d->setBranchLength( d->getBranchLength() + oldRoot->getBranchLength() );
        oldRoot->removeDescendants();
        oldRoot->setAncestor(nullptr);
        oldRoot->setBranchLength(0.0);
        }
}

void Tree::setAllFlags(bool tf) {

    for (Node* p : nodes)
        p->setFlag(tf);
}

void Tree::tokenizeTreeString(std::string& newickString, std::vector<std::string>& tokens) {
    
    std::string longToken = "";
    for (size_t i=0; i<newickString.size(); i++)
        {
        char x = newickString.at(i);
        if (x ==')' || x == '(' || x == ',' || x == ';' || x == ':')
            {
            if (longToken != "")
                {
                tokens.push_back(longToken);
                longToken = "";
                }
            tokens.push_back( std::string(1,x) );
            }
        else
            {
            longToken += x;
            }
        }
        
#   if 0
    for (std::string s : tokens)
        {
        std::cout << s << std::endl;
        }
#   endif
}
