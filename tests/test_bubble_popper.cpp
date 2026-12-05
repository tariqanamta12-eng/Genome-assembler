#include <gtest/gtest.h>

#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "assembler/core/BubblePopper.hpp"
#include "assembler/core/DeBruijnGraph.hpp"
#include "assembler/core/GraphSimplifier.hpp"
#include "assembler/core/KmerCounter.hpp"
#include "assembler/core/UnitigBuilder.hpp"

using assembler::BubblePopper;
using assembler::DeBruijnGraph;
using assembler::GraphSimplifier;
using assembler::KmerCounter;
using assembler::UnitigBuilder;

namespace {

// k = 9 is long enough that random sequences do not overlap by accident.
const std::size_t K = 9;

// 40 letters = 32 k-mers in a simple chain.
const std::string MAIN =
    "AAAGCGGCACTTGTGAAGTGTTCCCCACGCCGCTTGGGTC";

// MAIN with the letter at position 20 changed (T -> A, and T -> C).
const std::string ERROR_A =
    "AAAGCGGCACTTGTGAAGTGATCCCCACGCCGCTTGGGTC";

const std::string ERROR_C =
    "AAAGCGGCACTTGTGAAGTGCTCCCCACGCCGCTTGGGTC";

// The start of MAIN followed by one wrong letter (a dead-end tip).
const std::string TIP_END =
    "AAAGCGGCACTTGTGG";

// Reverse complement of a DNA sequence.
std::string reverseComplement(const std::string& sequence) {
    std::string result;
    result.reserve(sequence.size());

    for (auto it = sequence.rbegin(); it != sequence.rend(); ++it) {
        switch (*it) {
            case 'A': result += 'T'; break;
            case 'T': result += 'A'; break;
            case 'C': result += 'G'; break;
            case 'G': result += 'C'; break;
            default:
                throw std::invalid_argument("Invalid DNA base");
        }
    }

    return result;
}

// Builds a graph from MAIN (read three times) plus extra sequences (read once each).
DeBruijnGraph graphWith(const std::vector<std::string>& extras) {
    KmerCounter counter(K);

    // Three copies give the real path stronger support than any error.
    for (int i = 0; i < 3; ++i) {
        counter.addSequence(MAIN);
    }

    for (const std::string& sequence : extras) {
        counter.addSequence(sequence);
    }

    return DeBruijnGraph(std::move(counter));
}

}  // namespace

// ---- Graph shapes ----

// A clean sequence forms a simple chain.
TEST(BubbleShapes, CleanSequenceIsASimpleChain) {
    DeBruijnGraph g = graphWith({});

    EXPECT_EQ(g.nodeCount(), 32u);
    EXPECT_EQ(g.edgeCount(), 31u);
}

// One wrong letter in the middle makes two parallel paths.
TEST(BubbleShapes, SingleBubble) {
    DeBruijnGraph g = graphWith({ERROR_A});

    EXPECT_EQ(g.nodeCount(), 41u);
    EXPECT_EQ(g.edgeCount(), 41u);

    // Before the bubble, the two parallel paths, and after the bubble.
    EXPECT_EQ(UnitigBuilder().build(g).size(), 4u);
}

// The same error read from the other DNA strand gives the same shape.
TEST(BubbleShapes, BubbleOnOppositeStrand) {
    DeBruijnGraph g = graphWith({reverseComplement(ERROR_A)});

    EXPECT_EQ(g.nodeCount(), 41u);
    EXPECT_EQ(g.edgeCount(), 41u);
}

// Two different errors at the same position make three parallel paths.
TEST(BubbleShapes, ThreeWayBubble) {
    DeBruijnGraph g = graphWith({ERROR_A, ERROR_C});

    EXPECT_EQ(g.nodeCount(), 50u);
    EXPECT_EQ(g.edgeCount(), 51u);
}

// A tip adds one node and one edge.
TEST(BubbleShapes, TipOnly) {
    DeBruijnGraph g = graphWith({TIP_END});

    EXPECT_EQ(g.nodeCount(), 33u);
    EXPECT_EQ(g.edgeCount(), 32u);
}

// One tip and one bubble together.
TEST(BubbleShapes, TipAndBubble) {
    DeBruijnGraph g = graphWith({TIP_END, ERROR_A});

    EXPECT_EQ(g.nodeCount(), 42u);
    EXPECT_EQ(g.edgeCount(), 42u);
}

// ---- Step 7.3: finding bubbles (nothing is removed yet) ----

TEST(BubbleFinding, CleanSequenceHasNoBubbles) {
    DeBruijnGraph g = graphWith({});
    EXPECT_EQ(BubblePopper().countBubbles(g), 0u);
}

TEST(BubbleFinding, SingleBubbleIsFound) {
    DeBruijnGraph g = graphWith({ERROR_A});
    EXPECT_EQ(BubblePopper().countBubbles(g), 1u);
}

TEST(BubbleFinding, BubbleOnOppositeStrandIsStillOneBubble) {
    DeBruijnGraph g = graphWith({reverseComplement(ERROR_A)});
    EXPECT_EQ(BubblePopper().countBubbles(g), 1u);
}

TEST(BubbleFinding, ThreeWayBubbleCountsAsOne) {
    DeBruijnGraph g = graphWith({ERROR_A, ERROR_C});
    EXPECT_EQ(BubblePopper().countBubbles(g), 1u);
}

TEST(BubbleFinding, TipIsNotABubble) {
    DeBruijnGraph g = graphWith({TIP_END});
    EXPECT_EQ(BubblePopper().countBubbles(g), 0u);
}

TEST(BubbleFinding, OnlyTheBubbleIsFoundWhenATipIsAlsoPresent) {
    DeBruijnGraph g = graphWith({TIP_END, ERROR_A});
    EXPECT_EQ(BubblePopper().countBubbles(g), 1u);
}

TEST(BubbleFinding, PathsLongerThanTheLimitAreIgnored) {
    DeBruijnGraph g = graphWith({ERROR_A});
    EXPECT_EQ(BubblePopper(5).countBubbles(g), 0u);   // each path is 17 letters long
}

TEST(BubbleFinding, CountingDoesNotChangeTheGraph) {
    DeBruijnGraph g = graphWith({ERROR_A});
    std::size_t nodesBefore = g.nodeCount();
    BubblePopper().countBubbles(g);
    EXPECT_EQ(g.nodeCount(), nodesBefore);
}

// ---- Declaration checks ----

// Compile-time checks: if either one is wrong, the build stops with the message.
static_assert(std::is_base_of<GraphSimplifier, BubblePopper>::value,
              "BubblePopper must inherit from GraphSimplifier");

static_assert(!std::is_abstract<BubblePopper>::value,
              "BubblePopper must override simplify()");

// The real checks happen above, while compiling. This just gives them a test name.
TEST(BubblePopperDeclaration, CompilesAsAGraphSimplifier) {
    SUCCEED();
}