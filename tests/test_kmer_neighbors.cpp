#include <gtest/gtest.h>
#include <stdexcept>
#include "assembler/core/Kmer.hpp"

using assembler::Kmer;

TEST(KmerNeighbors, FromBitsRoundTrip) {
    Kmer original("ACGTAC");
    Kmer rebuilt = Kmer::fromBits(original.bits(), original.k());
    EXPECT_EQ(rebuilt, original);
    EXPECT_EQ(rebuilt.toString(), "ACGTAC");
}

TEST(KmerNeighbors, FromBitsInvalidKThrows) {
    EXPECT_THROW(Kmer::fromBits(0, 0), std::invalid_argument);
    EXPECT_THROW(Kmer::fromBits(0, 32), std::invalid_argument);
}

TEST(KmerNeighbors, Successor) {
    EXPECT_EQ(Kmer("ACG").successor('T').toString(), "CGT");
    EXPECT_EQ(Kmer("TTT").successor('A').toString(), "TTA");
}

TEST(KmerNeighbors, Predecessor) {
    EXPECT_EQ(Kmer("ACG").predecessor('T').toString(), "TAC");
    EXPECT_EQ(Kmer("AAA").predecessor('G').toString(), "GAA");
}

TEST(KmerNeighbors, SuccessorAndPredecessorUndoEachOther) {
    Kmer k("GATTACA");
    EXPECT_EQ(k.successor('C').predecessor('G'), k);  // 'G' is the dropped first letter
}

TEST(KmerNeighbors, InvalidBaseThrows) {
    EXPECT_THROW(Kmer("ACG").successor('N'), std::invalid_argument);
    EXPECT_THROW(Kmer("ACG").predecessor('N'), std::invalid_argument);
}
