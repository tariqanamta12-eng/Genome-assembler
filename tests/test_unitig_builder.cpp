#include <gtest/gtest.h>
#include <algorithm>
#include <memory>
#include <string>
#include <vector>
#include "assembler/core/Contig.hpp"
#include "assembler/core/ContigBuilder.hpp"
#include "assembler/core/DeBruijnGraph.hpp"
#include "assembler/core/KmerCounter.hpp"
#include "assembler/core/UnitigBuilder.hpp"

using assembler::Contig;
using assembler::ContigBuilder;
using assembler::DeBruijnGraph;
using assembler::KmerCounter;
using assembler::UnitigBuilder;

namespace {
DeBruijnGraph graphFrom(std::size_t k, const std::vector<std::string>& sequences) {
    KmerCounter counter(k);
    for (const auto& s : sequences)
        counter.addSequence(s);
    return DeBruijnGraph(std::move(counter));
}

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

// A contig may be written on either DNA strand, so accept both.
bool matchesEitherStrand(const std::string& actual, const std::string& expected) {
    return actual == expected || actual == reverseComplement(expected);
}

std::vector<std::size_t> lengths(const std::vector<Contig>& contigs) {
    std::vector<std::size_t> out;
    for (const auto& c : contigs)
        out.push_back(c.length());
    return out;
}
}  // namespace

TEST(UnitigBuilder, SingleChainBecomesOneContig) {
    DeBruijnGraph g = graphFrom(3, {"AACAGA"});
    auto contigs = UnitigBuilder().build(g);
    ASSERT_EQ(contigs.size(), 1u);
    EXPECT_TRUE(matchesEitherStrand(contigs[0].sequence(), "AACAGA"));
    EXPECT_EQ(contigs[0].name(), "contig_1");
}

TEST(UnitigBuilder, ReverseStrandReadsGiveTheSameContig) {
    DeBruijnGraph g = graphFrom(3, {"TCTGTT"});   // reverse complement of AACAGA
    auto contigs = UnitigBuilder().build(g);
    ASSERT_EQ(contigs.size(), 1u);
    EXPECT_TRUE(matchesEitherStrand(contigs[0].sequence(), "AACAGA"));
}

TEST(UnitigBuilder, MixedStrandReadsAreJoined) {
    // Two overlapping pieces, one given on the opposite strand.
    DeBruijnGraph g = graphFrom(3, {"AACAG", reverseComplement("CAGA")});
    auto contigs = UnitigBuilder().build(g);
    ASSERT_EQ(contigs.size(), 1u);
    EXPECT_TRUE(matchesEitherStrand(contigs[0].sequence(), "AACAGA"));
}

TEST(UnitigBuilder, BranchSplitsIntoThreeContigs) {
    // CAG is followed by AGA in one read and AGG in the other.
    DeBruijnGraph g = graphFrom(3, {"AACAGA", "AACAGG"});
    auto contigs = UnitigBuilder().build(g);
    ASSERT_EQ(contigs.size(), 3u);
    EXPECT_EQ(lengths(contigs), (std::vector<std::size_t>{5, 3, 3}));  // longest first
}

TEST(UnitigBuilder, CoverageIsTheAverageKmerCount) {
    DeBruijnGraph g = graphFrom(3, {"AACAGA", "AACAGA", "AACAGA"});
    auto contigs = UnitigBuilder().build(g);
    ASSERT_EQ(contigs.size(), 1u);
    EXPECT_DOUBLE_EQ(contigs[0].coverage(), 3.0);
}

TEST(UnitigBuilder, CircularGenomeIsNotAnEndlessLoop) {
    // AACAGAAC wraps around: AAC AAC -> a cycle of 5 k-mers.
    DeBruijnGraph g = graphFrom(3, {"AACAGAAC"});
    auto contigs = UnitigBuilder().build(g);
    ASSERT_EQ(contigs.size(), 1u);
    EXPECT_EQ(contigs[0].length(), 7u);            // 5 k-mers -> 3 + 5 - 1 letters
}

TEST(UnitigBuilder, EmptyGraphGivesNoContigs) {
    DeBruijnGraph g = graphFrom(3, {});
    EXPECT_TRUE(UnitigBuilder().build(g).empty());
}

TEST(UnitigBuilder, WorksThroughBasePointer) {
    DeBruijnGraph g = graphFrom(3, {"AACAGA"});
    std::unique_ptr<ContigBuilder> builder = std::make_unique<UnitigBuilder>();
    EXPECT_EQ(builder->build(g).size(), 1u);
}