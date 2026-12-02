#include "assembler/core/FastaWriter.hpp"
#include <iomanip>
#include <sstream>
#include "assembler/core/errors.hpp"

namespace assembler {

FastaWriter::FastaWriter(const std::string& path, std::size_t lineWidth)
    : path_(path), file_(path), lineWidth_(lineWidth == 0 ? 70 : lineWidth) {
    if (!file_.is_open())
        throw AssemblerError("Cannot create file: " + path);
}

void FastaWriter::write(const Contig& contig) {
    std::ostringstream header;
    header << '>' << contig.name() << " length=" << contig.length()
           << " cov=" << std::fixed << std::setprecision(1) << contig.coverage();
    file_ << header.str() << '\n';

    const std::string& seq = contig.sequence();
    for (std::size_t i = 0; i < seq.size(); i += lineWidth_)
        file_ << seq.substr(i, lineWidth_) << '\n';

    if (!file_)
        throw AssemblerError("Failed while writing to " + path_);
}

void FastaWriter::write(const std::vector<Contig>& contigs) {
    for (const Contig& contig : contigs)
        write(contig);
}

}  // namespace assembler