#include <gtest/gtest.h>
#include <cstdio>
#include <fstream>
#include <memory>
#include <string>
#include "assembler/core/errors.hpp"
#include "assembler/core/Fastqparser.hpp"

using assembler::FastqParser;
using assembler::FileParser;
using assembler::ParseError;

namespace {
// Writes a small temporary file for a test and returns its name.
std::string writeTemp(const std::string& name, const std::string& content) {
    std::ofstream out(name);
    out << content;
    return name;
}
}  // namespace

TEST(FastqParser, ReadsTwoRecords) {
    std::string path = writeTemp("tmp_two.fastq",
                                 "@r1\nACGT\n+\nIIII\n@r2\nGGCC\n+\n!!!!\n");
    FastqParser parser(path);

    auto a = parser.next();
    ASSERT_TRUE(a.has_value());
    EXPECT_EQ(a->name(), "r1");
    EXPECT_EQ(a->sequence(), "ACGT");
    EXPECT_EQ(a->quality(), "IIII");

    auto b = parser.next();
    ASSERT_TRUE(b.has_value());
    EXPECT_EQ(b->name(), "r2");
    EXPECT_EQ(b->sequence(), "GGCC");

    EXPECT_FALSE(parser.next().has_value());  // end of file
    std::remove(path.c_str());
}

TEST(FastqParser, WorksThroughBasePointer) {
    std::string path = writeTemp("tmp_poly.fastq", "@r1\nACGT\n+\nIIII\n");
    std::unique_ptr<FileParser> parser = std::make_unique<FastqParser>(path);

    auto read = parser->next();
    ASSERT_TRUE(read.has_value());
    EXPECT_EQ(read->length(), 4u);
    std::remove(path.c_str());
}

TEST(FastqParser, MissingFileThrows) {
    EXPECT_THROW(FastqParser parser("this_file_does_not_exist.fastq"), ParseError);
}

TEST(FastqParser, BadHeaderThrows) {
    std::string path = writeTemp("tmp_bad_header.fastq", "r1\nACGT\n+\nIIII\n");
    FastqParser parser(path);
    EXPECT_THROW(parser.next(), ParseError);
    std::remove(path.c_str());
}

TEST(FastqParser, LengthMismatchThrows) {
    std::string path = writeTemp("tmp_mismatch.fastq", "@r1\nACGT\n+\nIII\n");
    FastqParser parser(path);
    EXPECT_THROW(parser.next(), ParseError);
    std::remove(path.c_str());
}

TEST(FastqParser, TruncatedFileThrows) {
    std::string path = writeTemp("tmp_trunc.fastq", "@r1\nACGT\n");
    FastqParser parser(path);
    EXPECT_THROW(parser.next(), ParseError);
    std::remove(path.c_str());
}