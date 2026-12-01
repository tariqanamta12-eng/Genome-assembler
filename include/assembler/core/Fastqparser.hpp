#pragma once
#include <cstddef>
#include <fstream>
#include <optional>
#include <string>
#include "assembler/core/fileparser.hpp"

namespace assembler {

// Reads FASTQ files (4 lines per read: @name, sequence, +, quality).
class FastqParser : public FileParser {
public:
    // Throws ParseError if the file cannot be opened.
    explicit FastqParser(const std::string& path);

    // Throws ParseError if a record is malformed.
    std::optional<Read> next() override;

private:
    bool readLine(std::string& line);
    [[noreturn]] void fail(const std::string& message) const;

    std::string path_;
    std::ifstream file_;
    std::size_t lineNumber_ = 0;
};

}  // namespace assembler