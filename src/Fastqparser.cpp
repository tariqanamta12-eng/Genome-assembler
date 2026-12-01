#include "assembler/core/Fastqparser.hpp"
#include "assembler/core/errors.hpp"

namespace assembler {

FastqParser::FastqParser(const std::string& path) : path_(path), file_(path) {
    if (!file_.is_open())
        throw ParseError("Cannot open file: " + path);
}

bool FastqParser::readLine(std::string& line) {
    if (!std::getline(file_, line))
        return false;
    ++lineNumber_;
    if (!line.empty() && line.back() == '\r')  // handle Windows line endings
        line.pop_back();
    return true;
}

void FastqParser::fail(const std::string& message) const {
    throw ParseError(path_ + ":" + std::to_string(lineNumber_) + ": " + message);
}

std::optional<Read> FastqParser::next() {
    std::string header, sequence, plus, quality;

    // Skip blank lines; stop cleanly at end of file.
    do {
        if (!readLine(header))
            return std::nullopt;
    } while (header.empty());

    if (header[0] != '@')
        fail("expected '@' at start of read name");

    if (!readLine(sequence) || !readLine(plus) || !readLine(quality))
        fail("file ended in the middle of a record");

    if (plus.empty() || plus[0] != '+')
        fail("expected '+' separator line");

    if (sequence.size() != quality.size())
        fail("sequence and quality lengths differ");

    return Read(header.substr(1), sequence, quality);  // name without the '@'
}

}  // namespace assembler