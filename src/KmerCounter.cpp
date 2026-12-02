#include "assembler/core/KmerCounter.hpp"
#include <stdexcept>

namespace assembler {

KmerCounter::KmerCounter(std::size_t k) : k_(k) {
    if (k_ == 0 || k_ > Kmer::MAX_K)
        throw std::invalid_argument("k must be between 1 and 31");
}

void KmerCounter::addSequence(const std::string& sequence) {
    if (sequence.size() < k_)
        return;  // read is shorter than k: nothing to count

    for (std::size_t i = 0; i + k_ <= sequence.size(); ++i) {
        try {
            Kmer kmer(sequence.substr(i, k_));
            ++counts_[kmer.canonical().bits()];
            ++total_;
        } catch (const std::invalid_argument&) {
            // This window has a non-ACGT letter (e.g. 'N'): skip it.
        }
    }
}

void KmerCounter::addRead(const Read& read) {
    addSequence(read.sequence());
}

std::uint32_t KmerCounter::count(const Kmer& kmer) const {
    if (kmer.k() != k_)
        throw std::invalid_argument("k-mer length does not match the counter's k");
    auto it = counts_.find(kmer.canonical().bits());
    return (it == counts_.end()) ? 0 : it->second;
}

std::map<std::uint32_t, std::size_t> KmerCounter::histogram() const {
    std::map<std::uint32_t, std::size_t> hist;
    for (const auto& entry : counts_)
        ++hist[entry.second];
    return hist;
}

std::size_t KmerCounter::removeBelow(std::uint32_t minCount) {
    std::size_t removed = 0;
    for (auto it = counts_.begin(); it != counts_.end();) {
        if (it->second < minCount) {
            total_ -= it->second;
            it = counts_.erase(it);
            ++removed;
        } else {
            ++it;
        }
    }
    return removed;
}

bool KmerCounter::remove(const Kmer& kmer) {
    if (kmer.k() != k_)
        throw std::invalid_argument("k-mer length does not match the counter's k");
    auto it = counts_.find(kmer.canonical().bits());
    if (it == counts_.end())
        return false;
    total_ -= it->second;
    counts_.erase(it);
    return true;
}

std::vector<Kmer> KmerCounter::kmers() const {
    std::vector<Kmer> result;
    result.reserve(counts_.size());
    for (const auto& entry : counts_)
        result.push_back(Kmer::fromBits(entry.first, k_));
    return result;
}

}  // namespace assembler