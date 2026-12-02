#pragma once
#include "assembler/core/DeBruijnGraph.hpp"
#include <stdexcept>
#include <utility>

namespace assembler {

namespace {
constexpr char BASES[4] = {'A', 'C', 'G', 'T'};
}  // namespace

DeBruijnGraph::DeBruijnGraph(KmerCounter counter) : counter_(std::move(counter)) {}

bool DeBruijnGraph::contains(const Kmer& kmer) const {
    return counter_.count(kmer) > 0;
}

std::vector<Kmer> DeBruijnGraph::successors(const Kmer& kmer) const {
    if (kmer.k() != k())
        throw std::invalid_argument("k-mer length does not match the graph's k");
    std::vector<Kmer> result;
    for (char base : BASES) {
        Kmer next = kmer.successor(base);
        if (contains(next))
            result.push_back(next);
    }
    return result;
}

std::vector<Kmer> DeBruijnGraph::predecessors(const Kmer& kmer) const {
    if (kmer.k() != k())
        throw std::invalid_argument("k-mer length does not match the graph's k");
    std::vector<Kmer> result;
    for (char base : BASES) {
        Kmer previous = kmer.predecessor(base);
        if (contains(previous))
            result.push_back(previous);
    }
    return result;
}

std::size_t DeBruijnGraph::edgeCount() const {
    // Every edge exists twice: once on each DNA strand (u->v and rc(v)->rc(u)).
    // So we count the edges seen from every k-mer on both strands, then halve.
    // An edge that is its own reverse complement was only seen once, so it is
    // added back before halving.
    std::size_t seen = 0, selfComplementary = 0;
    for (const Kmer& node : counter_.kmers()) {
        std::vector<Kmer> strands{node};
        Kmer other = node.reverseComplement();
        if (other != node)
            strands.push_back(other);

        for (const Kmer& strand : strands) {
            Kmer strandRc = strand.reverseComplement();
            for (const Kmer& next : successors(strand)) {
                ++seen;
                if (next == strandRc)
                    ++selfComplementary;
            }
        }
    }
    return (seen + selfComplementary) / 2;
}

}  // namespace assembler