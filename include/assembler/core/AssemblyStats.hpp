#pragma once
#include <cstddef>
#include <iosfwd>
#include <vector>
#include "assembler/core/Contig.hpp"

namespace assembler {

// Summary numbers for a set of contigs.
class AssemblyStats {
public:
    explicit AssemblyStats(const std::vector<Contig>& contigs);

    std::size_t contigCount() const { return contigCount_; }
    std::size_t totalLength() const { return totalLength_; }
    std::size_t longest() const { return longest_; }
    // N50: contigs of this length or longer hold at least half of all letters.
    std::size_t n50() const { return n50_; }
    // L50: how many contigs it takes to reach half of all letters.
    std::size_t l50() const { return l50_; }
    double gcPercent() const { return gcPercent_; }

    void print(std::ostream& out) const;

private:
    std::size_t contigCount_ = 0;
    std::size_t totalLength_ = 0;
    std::size_t longest_ = 0;
    std::size_t n50_ = 0;
    std::size_t l50_ = 0;
    double gcPercent_ = 0.0;
};

}  // namespace assembler