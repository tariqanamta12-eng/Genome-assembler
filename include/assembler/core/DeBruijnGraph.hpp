#pragma once
#include <cstddef>
#include <cstdint>
#include <vector>
#include "assembler/core/Kmer.hpp"
#include "assembler/core/KmerCounter.hpp"

namespace assembler {

// A de Bruijn graph: every k-mer that was counted is a node, and two k-mers
// are joined by an edge when the second starts with the last k-1 letters of
// the first (ACG -> CGT).
//
// The edges are not stored. To find the neighbours of a k-mer we try the four
// possible next letters (A, C, G, T) and keep the ones that exist as nodes.
// A k-mer and its reverse complement are the same node.
class DeBruijnGraph {
public:
    // Takes over a (usually already filtered) counter.
    explicit DeBruijnGraph(KmerCounter counter);

    std::size_t k() const { return counter_.k(); }
    std::size_t nodeCount() const { return counter_.distinctKmers(); }
    std::size_t edgeCount() const;

    // Every node, in canonical form (order not defined).
    std::vector<Kmer> nodes() const { return counter_.kmers(); }

    // True if this k-mer (on either strand) is a node.
    bool contains(const Kmer& kmer) const;

    // How many times this k-mer was seen in the reads (0 if not a node).
    std::uint32_t coverage(const Kmer& kmer) const { return counter_.count(kmer); }

    // Deletes a node (either strand). Returns false if it was not in the graph.
    bool removeNode(const Kmer& kmer) { return counter_.remove(kmer); }

    // K-mers that can follow / precede `kmer` when reading along the DNA.
    // They are returned in reading orientation, not canonical form.
    // Throws std::invalid_argument if kmer.k() != k().
    std::vector<Kmer> successors(const Kmer& kmer) const;
    std::vector<Kmer> predecessors(const Kmer& kmer) const;

private:
    KmerCounter counter_;
};

}  // namespace assembler