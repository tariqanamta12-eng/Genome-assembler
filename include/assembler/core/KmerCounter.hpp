#pragma once
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>
#include "assembler/core/Kmer.hpp"
#include "assembler/core/Read.hpp"

namespace assembler {

// Counts how many times each canonical k-mer appears in a set of reads.
class KmerCounter {
public:
    // Throws std::invalid_argument if k is 0 or larger than Kmer::MAX_K.
    explicit KmerCounter(std::size_t k);

    // Slides a window of length k along the sequence and counts every k-mer.
    // Windows containing a letter other than A/C/G/T (such as 'N') are skipped.
    void addSequence(const std::string& sequence);
    void addRead(const Read& read);

    std::size_t k() const { return k_; }
    std::uint64_t totalKmers() const { return total_; }       // every k-mer counted
    std::size_t distinctKmers() const { return counts_.size(); }  // different k-mers

    // How often this k-mer (either strand) was seen; 0 if never.
    // Throws std::invalid_argument if kmer.k() != k().
    std::uint32_t count(const Kmer& kmer) const;

    // Maps "times seen" -> "how many distinct k-mers were seen that often".
    std::map<std::uint32_t, std::size_t> histogram() const;

    // Deletes k-mers seen fewer than minCount times. Returns how many were removed.
    std::size_t removeBelow(std::uint32_t minCount);

    // Deletes one k-mer (either strand). Returns false if it was not counted.
    // Throws std::invalid_argument if kmer.k() != k().
    bool remove(const Kmer& kmer);

    // Every distinct k-mer being counted, in canonical form (order not defined).
    std::vector<Kmer> kmers() const;

private:
    std::size_t k_;
    std::uint64_t total_ = 0;
    // key = the canonical k-mer's 2-bit number, value = how many times seen
    std::unordered_map<std::uint64_t, std::uint32_t> counts_;
};

}  // namespace assembler