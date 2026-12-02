#include <gtest/gtest.h>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include "assembler/core/DeBruijnGraph.hpp"
#include "assembler/core/GraphSimplifier.hpp"
#include "assembler/core/Kmer.hpp"
#include "assembler/core/KmerCounter.hpp"
#include "assembler/core/TipRemover.hpp"
#include "assembler/core/UnitigBuilder.hpp"

using assembler::DeBruijnGraph;
using assembler::GraphSimplifier;
using assembler::Kmer;
using assembler::KmerCounter;
using assembler::TipRemover;
using assembler::UnitigBuilder;

namespace {
// k = 9 is long enough that random sequences do not overlap by accident.
const std::size_t K = 9;
const std::string MAIN  = "AAAGCGGCACTTGTGAAGTGTTCCCCACGCCGCTTGGGTC";   // 40 letters, 32 k-mers
const std::string TIP_END   = "AAAGCGGCACTTGTGG";    // follows MAIN, then one wrong letter
const std::string TIP_START = "TAAGCGGCACTTGTGA";    // one wrong letter, then follows MAIN
const std::string LONG_BRANCH = "AAAGCGGCACTTGTGTCTGTGTTGTTCGCGTGGTG";  // 20 wrong k-mers
const std::string ISOLATED = "CTGAGACAAAGCAC";       // unrelated 14-letter piece

std::string reverseComplement(const std::string& s) {
    std::string out(s.rbegin(), s.rend());
    for (char& c : out) {
        switch (c) {
            case 'A': c = 'T'; break;
            case 'T': c = 'A'; break;
            case 'C': c = 'G'; break;
            case 'G': c = 'C'; break;
        }
    }
    return out;
}

// The main sequence is read three times; the error read only once,
// like a real error that is rare compared with the true sequence.
DeBruijnGraph graphWith(const std::string& extra) {
    KmerCounter counter(K);
    for (int i = 0; i < 3; ++i)
        counter.addSequence(MAIN);
    if (!extra.empty())
        counter.addSequence(extra);
    return DeBruijnGraph(std::move(counter));
}

bool isMain(const std::string& s) {
    return s == MAIN || s == reverseComplement(MAIN);
}
}  // namespace

TEST(KmerCounterRemove, RemovesEitherStrand) {
    KmerCounter counter(3);
    counter.addSequence("AACAGA");                 // 4 k-mers
    EXPECT_TRUE(counter.remove(Kmer("CTG")));      // CTG is the reverse complement of CAG
    EXPECT_EQ(counter.distinctKmers(), 3u);
    EXPECT_EQ(counter.totalKmers(), 3u);
    EXPECT_EQ(counter.count(Kmer("CAG")), 0u);
    EXPECT_FALSE(counter.remove(Kmer("CAG")));     // already gone
    EXPECT_THROW(counter.remove(Kmer("ACGT")), std::invalid_argument);
}

TEST(DeBruijnGraphRemove, RemoveNodeDisconnectsNeighbours) {
    KmerCounter counter(3);
    counter.addSequence("AACAGA");
    DeBruijnGraph g(std::move(counter));
    EXPECT_TRUE(g.removeNode(Kmer("CAG")));
    EXPECT_EQ(g.nodeCount(), 3u);
    EXPECT_FALSE(g.contains(Kmer("CAG")));
    EXPECT_TRUE(g.successors(Kmer("ACA")).empty());
}

TEST(UnitigPaths, EveryNodeIsInExactlyOnePath) {
    DeBruijnGraph g = graphWith(TIP_END);
    auto paths = UnitigBuilder().paths(g);
    std::size_t total = 0;
    for (const auto& p : paths)
        total += p.size();
    EXPECT_EQ(total, g.nodeCount());
    EXPECT_EQ(paths.size(), 3u);        // before the tip, the tip, after the tip
    EXPECT_EQ(paths[0].size(), 25u);    // longest first
}

TEST(TipRemover, RemovesTipHangingOffTheEnd) {
    DeBruijnGraph g = graphWith(TIP_END);
    ASSERT_EQ(UnitigBuilder().build(g).size(), 3u);

    EXPECT_EQ(TipRemover().simplify(g), 1u);

    auto contigs = UnitigBuilder().build(g);
    ASSERT_EQ(contigs.size(), 1u);
    EXPECT_TRUE(isMain(contigs[0].sequence()));
}

TEST(TipRemover, RemovesTipAtTheStartButKeepsTheRealFirstKmer) {
    // The wrong first k-mer and the real first k-mer both look like twigs.
    // The weaker one (the error) must be the one removed.
    DeBruijnGraph g = graphWith(TIP_START);
    EXPECT_EQ(TipRemover().simplify(g), 1u);

    auto contigs = UnitigBuilder().build(g);
    ASSERT_EQ(contigs.size(), 1u);
    EXPECT_EQ(contigs[0].length(), MAIN.size());      // nothing lost from the real sequence
    EXPECT_TRUE(isMain(contigs[0].sequence()));
}

TEST(TipRemover, KeepsBranchesLongerThanTheLimit) {
    // The first 15 letters (before the fork) are short and end at a junction, but
    // they are better supported than the branches, so they must not be removed.
    DeBruijnGraph g = graphWith(LONG_BRANCH);
    EXPECT_EQ(TipRemover().simplify(g), 0u);          // default limit is 2 * k = 18 letters
    EXPECT_EQ(UnitigBuilder().build(g).size(), 3u);
}

TEST(TipRemover, CustomLimitRemovesLongerBranches) {
    DeBruijnGraph g = graphWith(LONG_BRANCH);
    EXPECT_EQ(TipRemover(100).simplify(g), 20u);
    auto contigs = UnitigBuilder().build(g);
    ASSERT_EQ(contigs.size(), 1u);
    EXPECT_TRUE(isMain(contigs[0].sequence()));
}

TEST(TipRemover, KeepsIsolatedPieces) {
    // Both ends of an isolated piece are dead ends, so it is not a tip.
    KmerCounter counter(K);
    for (int i = 0; i < 3; ++i) {
        counter.addSequence(MAIN);
        counter.addSequence(ISOLATED);
    }
    DeBruijnGraph g(std::move(counter));
    EXPECT_EQ(TipRemover().simplify(g), 0u);
    EXPECT_EQ(UnitigBuilder().build(g).size(), 2u);
}

TEST(TipRemover, CleanGraphIsUnchanged) {
    DeBruijnGraph g = graphWith("");
    std::size_t before = g.nodeCount();
    EXPECT_EQ(TipRemover().simplify(g), 0u);
    EXPECT_EQ(g.nodeCount(), before);
}

TEST(TipRemover, WorksThroughBasePointer) {
    DeBruijnGraph g = graphWith(TIP_END);
    std::unique_ptr<GraphSimplifier> cleaner = std::make_unique<TipRemover>();
    EXPECT_EQ(cleaner->simplify(g), 1u);
}