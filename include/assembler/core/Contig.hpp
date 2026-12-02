#pragma once
#include <cstddef>
#include <string>
#include <utility>

namespace assembler {

// One assembled piece of DNA, with a name and its average k-mer coverage.
class Contig {
public:
    Contig(std::string name, std::string sequence, double coverage)
        : name_(std::move(name)), sequence_(std::move(sequence)), coverage_(coverage) {}

    const std::string& name() const { return name_; }
    const std::string& sequence() const { return sequence_; }
    double coverage() const { return coverage_; }
    std::size_t length() const { return sequence_.size(); }

private:
    std::string name_;
    std::string sequence_;
    double coverage_;
};

}  // namespace assembler