#pragma once
#include <cstddef>
#include <fstream>
#include <string>
#include <vector>
#include "assembler/core/Contig.hpp"

namespace assembler {

// Writes contigs to a FASTA file. The file is opened in the constructor and
// closed automatically when the object is destroyed (RAII).
class FastaWriter {
public:
    // Throws AssemblerError if the file cannot be created.
    explicit FastaWriter(const std::string& path, std::size_t lineWidth = 70);

    void write(const Contig& contig);
    void write(const std::vector<Contig>& contigs);

private:
    std::string path_;
    std::ofstream file_;
    std::size_t lineWidth_;
};

}  // namespace assembler