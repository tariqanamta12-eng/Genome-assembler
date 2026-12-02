#include <gtest/gtest.h>
#include <sstream>
#include <string>
#include <vector>
#include "assembler/core/AssemblyStats.hpp"
#include "assembler/core/Contig.hpp"

using assembler::AssemblyStats;
using assembler::Contig;

namespace {
Contig contigOfLength(std::size_t n) {
    return Contig("c", std::string(n, 'A'), 1.0);
}
}  // namespace

TEST(AssemblyStats, BasicNumbers) {
    AssemblyStats s({contigOfLength(100), contigOfLength(50), contigOfLength(30), contigOfLength(20)});
    EXPECT_EQ(s.contigCount(), 4u);
    EXPECT_EQ(s.totalLength(), 200u);
    EXPECT_EQ(s.longest(), 100u);
    EXPECT_EQ(s.n50(), 100u);   // the longest contig alone already holds half
    EXPECT_EQ(s.l50(), 1u);
}

TEST(AssemblyStats, N50NeedsSeveralContigs) {
    // total 290, half 145: 80 + 70 = 150 reaches it, so N50 = 70 and L50 = 2.
    AssemblyStats s({contigOfLength(80), contigOfLength(70), contigOfLength(50),
                     contigOfLength(40), contigOfLength(30), contigOfLength(20)});
    EXPECT_EQ(s.n50(), 70u);
    EXPECT_EQ(s.l50(), 2u);
}

TEST(AssemblyStats, GcPercent) {
    AssemblyStats s({Contig("a", "GGCC", 1.0), Contig("b", "AATT", 1.0)});
    EXPECT_DOUBLE_EQ(s.gcPercent(), 50.0);
}

TEST(AssemblyStats, EmptyInputGivesZeros) {
    AssemblyStats s(std::vector<Contig>{});
    EXPECT_EQ(s.contigCount(), 0u);
    EXPECT_EQ(s.n50(), 0u);
    EXPECT_EQ(s.l50(), 0u);
    EXPECT_DOUBLE_EQ(s.gcPercent(), 0.0);
}

TEST(AssemblyStats, PrintShowsTheNumbers) {
    AssemblyStats s({contigOfLength(100)});
    std::ostringstream out;
    s.print(out);
    EXPECT_NE(out.str().find("N50"), std::string::npos);
    EXPECT_NE(out.str().find("100 bp"), std::string::npos);
}