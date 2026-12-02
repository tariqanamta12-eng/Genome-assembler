#include <gtest/gtest.h>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>
#include "assembler/core/DeBruijnGraph.hpp"
#include "assembler/core/Kmer.hpp"
#include "assembler/core/KmerCounter.hpp"

using assembler::DeBruijnGraph;
using assembler::Kmer;
using assembler::KmerCounter;

namespace {
// Turns a list of k-mers into sorted strings so tests are easy to compare.
std::vector<std::string> names(const std::vector<Kmer>& kmers) {
    std::vector<std::string> out;
    for (const Kmer& k : kmers)
        out.push_back(k.toString());
    std::sort(out.begin(), out.end());
    return out;
}

DeBruijnGraph graphFrom(std::size_t k, const std::vector<std::string>& sequences) {
    KmerCounter counter(k);
    for (const auto& s : sequences)
        counter.addSequence(s);
    return DeBruijnGraph(std::move(counter));
}
}  // namespace

TEST(KmerCounterKmers, ListsEveryDistinctKmerOnce) {
    KmerCounter counter(3);
    counter.addSequence("AACAGA");
    EXPECT_EQ(counter.kmers().size(), 4u);
}

TEST(DeBruijnGraph, SimpleChain) {
    // AACAGA with k=3 gives the chain AAC -> ACA -> CAG -> AGA
    DeBruijnGraph g = graphFrom(3, {"AACAGA"});
    EXPECT_EQ(g.nodeCount(), 4u);
    EXPECT_EQ(g.edgeCount(), 3u);
}

TEST(DeBruijnGraph, SuccessorsAndPredecessors) {
    DeBruijnGraph g = graphFrom(3, {"AACAGA"});
    EXPECT_EQ(names(g.successors(Kmer("AAC"))), (std::vector<std::string>{"ACA"}));
    EXPECT_EQ(names(g.successors(Kmer("CAG"))), (std::vector<std::string>{"AGA"}));
    EXPECT_TRUE(g.successors(Kmer("AGA")).empty());        // end of the chain
    EXPECT_EQ(names(g.predecessors(Kmer("AGA"))), (std::vector<std::string>{"CAG"}));
    EXPECT_TRUE(g.predecessors(Kmer("AAC")).empty());      // start of the chain
}

TEST(DeBruijnGraph, ContainsEitherStrand) {
    DeBruijnGraph g = graphFrom(3, {"AACAGA"});
    EXPECT_TRUE(g.contains(Kmer("CAG")));
    EXPECT_TRUE(g.contains(Kmer("CTG")));    // reverse complement of CAG
    EXPECT_FALSE(g.contains(Kmer("TTT")));
}

TEST(DeBruijnGraph, ReverseStrandGivesSameGraph) {
    // TCTGTT is the reverse complement of AACAGA.
    DeBruijnGraph forward = graphFrom(3, {"AACAGA"});
    DeBruijnGraph reverse = graphFrom(3, {"TCTGTT"});
    EXPECT_EQ(reverse.nodeCount(), forward.nodeCount());
    EXPECT_EQ(reverse.edgeCount(), forward.edgeCount());
}

TEST(DeBruijnGraph, BranchHasTwoSuccessors) {
    // Two reads that agree up to CAG, then differ: AGA or AGG.
    DeBruijnGraph g = graphFrom(3, {"AACAGA", "AACAGG"});
    EXPECT_EQ(g.nodeCount(), 5u);
    EXPECT_EQ(g.edgeCount(), 4u);
    EXPECT_EQ(names(g.successors(Kmer("CAG"))), (std::vector<std::string>{"AGA", "AGG"}));
}

TEST(DeBruijnGraph, FilteringRemovesNodes) {
    KmerCounter counter(3);
    counter.addSequence("AACAGA");
    counter.addSequence("AACAGA");
    counter.addSequence("AACAGG");   // AGG is seen only once
    counter.removeBelow(2);
    DeBruijnGraph g(std::move(counter));
    EXPECT_EQ(g.nodeCount(), 4u);
    EXPECT_FALSE(g.contains(Kmer("AGG")));
}

TEST(DeBruijnGraph, WrongLengthThrows) {
    DeBruijnGraph g = graphFrom(3, {"AACAGA"});
    EXPECT_THROW(g.successors(Kmer("ACGT")), std::invalid_argument);
    EXPECT_THROW(g.predecessors(Kmer("ACGT")), std::invalid_argument);
}
