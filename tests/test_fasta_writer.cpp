#include <gtest/gtest.h>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>
#include "assembler/core/Contig.hpp"
#include "assembler/core/FastaWriter.hpp"
#include "assembler/core/errors.hpp"

using assembler::AssemblerError;
using assembler::Contig;
using assembler::FastaWriter;

namespace {
std::vector<std::string> readLines(const std::string& path) {
    std::ifstream in(path);
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line))
        lines.push_back(line);
    return lines;
}
}  // namespace

TEST(FastaWriter, WritesHeaderAndWrapsLines) {
    const std::string path = "tmp_out.fasta";
    {
        FastaWriter writer(path, 70);
        writer.write(Contig("contig_1", std::string(150, 'A'), 12.34));
    }   // writer goes out of scope here, which closes the file
    auto lines = readLines(path);
    ASSERT_EQ(lines.size(), 4u);
    EXPECT_EQ(lines[0], ">contig_1 length=150 cov=12.3");
    EXPECT_EQ(lines[1].size(), 70u);
    EXPECT_EQ(lines[2].size(), 70u);
    EXPECT_EQ(lines[3].size(), 10u);
    std::remove(path.c_str());
}

TEST(FastaWriter, WritesSeveralContigs) {
    const std::string path = "tmp_multi.fasta";
    {
        FastaWriter writer(path);
        writer.write(std::vector<Contig>{Contig("a", "ACGT", 1.0), Contig("b", "GGCC", 2.0)});
    }
    auto lines = readLines(path);
    ASSERT_EQ(lines.size(), 4u);
    EXPECT_EQ(lines[0], ">a length=4 cov=1.0");
    EXPECT_EQ(lines[1], "ACGT");
    EXPECT_EQ(lines[2], ">b length=4 cov=2.0");
    EXPECT_EQ(lines[3], "GGCC");
    std::remove(path.c_str());
}

TEST(FastaWriter, UnwritablePathThrows) {
    EXPECT_THROW(FastaWriter writer("/no_such_folder/out.fasta"), AssemblerError);
}