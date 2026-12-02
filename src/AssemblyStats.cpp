#include "assembler/core/AssemblyStats.hpp"
#include <algorithm>
#include <functional>
#include <iomanip>
#include <ostream>

namespace assembler {

AssemblyStats::AssemblyStats(const std::vector<Contig>& contigs)
    : contigCount_(contigs.size()) {
    std::vector<std::size_t> lengths;
    std::size_t gcLetters = 0;

    for (const Contig& contig : contigs) {
        lengths.push_back(contig.length());
        totalLength_ += contig.length();
        for (char base : contig.sequence())
            if (base == 'G' || base == 'C')
                ++gcLetters;
    }
    if (lengths.empty())
        return;

    std::sort(lengths.begin(), lengths.end(), std::greater<std::size_t>());
    longest_ = lengths.front();
    gcPercent_ = 100.0 * static_cast<double>(gcLetters) / static_cast<double>(totalLength_);

    // Walk down from the longest contig until half of all letters are covered.
    std::size_t running = 0;
    for (std::size_t i = 0; i < lengths.size(); ++i) {
        running += lengths[i];
        if (2 * running >= totalLength_) {
            n50_ = lengths[i];
            l50_ = i + 1;
            break;
        }
    }
}

void AssemblyStats::print(std::ostream& out) const {
    out << "========== Assembly statistics ==========\n"
        << "Contigs          : " << contigCount_ << "\n"
        << "Total length     : " << totalLength_ << " bp\n"
        << "Longest contig   : " << longest_ << " bp\n"
        << "N50              : " << n50_ << " bp\n"
        << "L50              : " << l50_ << "\n"
        << "GC content       : " << std::fixed << std::setprecision(1) << gcPercent_ << " %\n"
        << "=========================================\n";
}

}  // namespace assembler