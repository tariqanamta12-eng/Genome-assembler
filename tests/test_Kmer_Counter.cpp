#include <gtest/gtest.h>
#include <stdexcept>
#include "assembler/core/Kmer.hpp"
#include "assembler/core/KmerCounter.hpp"
#include "assembler/core/Read.hpp"

using assembler::Kmer;
using assembler::KmerCounter;
using assembler::Read;

TEST(KmerCounter, BothStrandsCountAsOneKmer) {
    // "ACGT" with k=3 gives ACG and CGT, which are reverse complements.
    KmerCounter counter(3);
    counter.addSequence("ACGT");
    EXPECT_EQ(counter.totalKmers(), 2u);
    EXPECT_EQ(counter.distinctKmers(), 1u);
    EXPECT_EQ(counter.count(Kmer("ACG")), 2u);
    EXPECT_EQ(counter.count(Kmer("CGT")), 2u);
}

TEST(KmerCounter, SkipsWindowsWithN) {
    KmerCounter counter(3);
    counter.addSequence("ACGNACG");  // only the first and last windows are valid
    EXPECT_EQ(counter.totalKmers(), 2u);
    EXPECT_EQ(counter.count(Kmer("ACG")), 2u);
}

TEST(KmerCounter, ShortSequenceIsIgnored) {
    KmerCounter counter(5);
    counter.addSequence("ACG");
    EXPECT_EQ(counter.totalKmers(), 0u);
    EXPECT_EQ(counter.distinctKmers(), 0u);
}

TEST(KmerCounter, UnseenKmerHasCountZero) {
    KmerCounter counter(3);
    counter.addSequence("AAAAA");
    EXPECT_EQ(counter.count(Kmer("GGG")), 0u);
}

TEST(KmerCounter, AddReadWorks) {
    KmerCounter counter(4);
    counter.addRead(Read("r1", "AAAAAA", "IIIIII"));
    EXPECT_EQ(counter.totalKmers(), 3u);
    EXPECT_EQ(counter.count(Kmer("AAAA")), 3u);
}

TEST(KmerCounter, HistogramAndRemoveBelow) {
    KmerCounter counter(3);
    counter.addSequence("AAAAA");  // AAA seen 3 times
    counter.addSequence("ACG");    // ACG seen once

    auto hist = counter.histogram();
    EXPECT_EQ(hist.size(), 2u);
    EXPECT_EQ(hist[1], 1u);  // one k-mer seen once
    EXPECT_EQ(hist[3], 1u);  // one k-mer seen three times

    EXPECT_EQ(counter.removeBelow(2), 1u);
    EXPECT_EQ(counter.distinctKmers(), 1u);
    EXPECT_EQ(counter.totalKmers(), 3u);
    EXPECT_EQ(counter.count(Kmer("ACG")), 0u);
}

TEST(KmerCounter, InvalidKThrows) {
    EXPECT_THROW(KmerCounter counter(0), std::invalid_argument);
    EXPECT_THROW(KmerCounter counter(32), std::invalid_argument);
}

TEST(KmerCounter, WrongLengthQueryThrows) {
    KmerCounter counter(3);
    EXPECT_THROW(counter.count(Kmer("ACGT")), std::invalid_argument);
}