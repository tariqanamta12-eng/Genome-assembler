#include "assembler/core/UnitigBuilder.hpp"
#include <algorithm>
#include <cstdint>
#include <string>
#include <unordered_set>

namespace assembler {

namespace {

// Walks backwards from `node` while the path does not branch, and returns the
// k-mer where the unitig starts.
Kmer findStart(const DeBruijnGraph& graph, const Kmer& node) {
    std::unordered_set<std::uint64_t> onPath{node.canonical().bits()};
    Kmer start = node;
    while (true) {
        std::vector<Kmer> before = graph.predecessors(start);
        if (before.size() != 1)
            break;                                  // start of a path, or a branch
        Kmer previous = before[0];
        if (graph.successors(previous).size() != 1)
            break;                                  // previous k-mer branches off
        if (!onPath.insert(previous.canonical().bits()).second)
            break;                                  // we went all the way round a cycle
        start = previous;
    }
    return start;
}

struct RawContig {
    std::string sequence;
    double coverage;
};

}  // namespace

std::vector<Contig> UnitigBuilder::build(const DeBruijnGraph& graph) const {
    // Sort the nodes so the output is the same every time the program runs.
    std::vector<Kmer> nodes = graph.nodes();
    std::sort(nodes.begin(), nodes.end());

    std::unordered_set<std::uint64_t> visited;
    std::vector<RawContig> raw;

    for (const Kmer& node : nodes) {
        if (visited.count(node.bits()))
            continue;                               // already part of a contig

        Kmer current = findStart(graph, node);
        std::string sequence = current.toString();
        std::uint64_t coverageSum = graph.coverage(current);
        std::size_t kmerCount = 1;
        visited.insert(current.canonical().bits());

        // Walk forward, adding one letter per step, until the path branches.
        while (true) {
            std::vector<Kmer> after = graph.successors(current);
            if (after.size() != 1)
                break;
            Kmer next = after[0];
            if (graph.predecessors(next).size() != 1)
                break;                              // another path also leads here
            if (!visited.insert(next.canonical().bits()).second)
                break;                              // already used (cycle closed)
            sequence.push_back("ACGT"[next.bits() & 3]);  // last letter of `next`
            coverageSum += graph.coverage(next);
            ++kmerCount;
            current = next;
        }

        raw.push_back({sequence, static_cast<double>(coverageSum) / kmerCount});
    }

    // Longest contig first.
    std::stable_sort(raw.begin(), raw.end(),
                     [](const RawContig& a, const RawContig& b) {
                         return a.sequence.size() > b.sequence.size();
                     });

    std::vector<Contig> contigs;
    for (std::size_t i = 0; i < raw.size(); ++i)
        contigs.emplace_back("contig_" + std::to_string(i + 1), raw[i].sequence, raw[i].coverage);
    return contigs;
}

}  // namespace assembler