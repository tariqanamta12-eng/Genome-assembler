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

}  // namespace

std::vector<std::vector<Kmer>> UnitigBuilder::paths(const DeBruijnGraph& graph) const {
    // Sort the nodes so the output is the same every time the program runs.
    std::vector<Kmer> nodes = graph.nodes();
    std::sort(nodes.begin(), nodes.end());

    std::unordered_set<std::uint64_t> visited;
    std::vector<std::vector<Kmer>> result;

    for (const Kmer& node : nodes) {
        if (visited.count(node.bits()))
            continue;                               // already part of a path

        Kmer current = findStart(graph, node);
        std::vector<Kmer> path{current};
        visited.insert(current.canonical().bits());

        // Walk forward until the path branches.
        while (true) {
            std::vector<Kmer> after = graph.successors(current);
            if (after.size() != 1)
                break;
            Kmer next = after[0];
            if (graph.predecessors(next).size() != 1)
                break;                              // another path also leads here
            if (!visited.insert(next.canonical().bits()).second)
                break;                              // already used (cycle closed)
            path.push_back(next);
            current = next;
        }
        result.push_back(std::move(path));
    }

    // Longest path first.
    std::stable_sort(result.begin(), result.end(),
                     [](const std::vector<Kmer>& a, const std::vector<Kmer>& b) {
                         return a.size() > b.size();
                     });
    return result;
}

std::vector<Contig> UnitigBuilder::build(const DeBruijnGraph& graph) const {
    std::vector<Contig> contigs;
    std::size_t number = 1;
    for (const std::vector<Kmer>& path : paths(graph)) {
        std::string sequence = path[0].toString();
        std::uint64_t coverageSum = graph.coverage(path[0]);
        for (std::size_t i = 1; i < path.size(); ++i) {
            sequence.push_back("ACGT"[path[i].bits() & 3]);   // last letter of the k-mer
            coverageSum += graph.coverage(path[i]);
        }
        contigs.emplace_back("contig_" + std::to_string(number++), sequence,
                             static_cast<double>(coverageSum) / path.size());
    }
    return contigs;
}

}  // namespace assembler