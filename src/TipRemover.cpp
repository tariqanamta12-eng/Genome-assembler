#include "assembler/core/TipRemover.hpp"
#include <algorithm>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>
#include "assembler/core/UnitigBuilder.hpp"

namespace assembler {

namespace {

// True if the k-mer before `head` is part of a junction (it also leads
// somewhere else, or something else also leads into `head`).
bool headJoinsJunction(const DeBruijnGraph& graph, const Kmer& head) {
    std::vector<Kmer> before = graph.predecessors(head);
    if (before.empty())
        return false;
    if (before.size() >= 2)
        return true;
    return graph.successors(before[0]).size() >= 2;
}

// Same idea at the other end of the path.
bool tailJoinsJunction(const DeBruijnGraph& graph, const Kmer& tail) {
    std::vector<Kmer> after = graph.successors(tail);
    if (after.empty())
        return false;
    if (after.size() >= 2)
        return true;
    return graph.predecessors(after[0]).size() >= 2;
}

bool isTip(const DeBruijnGraph& graph, const Kmer& head, const Kmer& tail) {
    bool headIsDeadEnd = graph.predecessors(head).empty();
    bool tailIsDeadEnd = graph.successors(tail).empty();
    if (headIsDeadEnd == tailIsDeadEnd)
        return false;    // isolated piece, or joined at both ends: not a tip
    return headIsDeadEnd ? tailJoinsJunction(graph, tail)
                         : headJoinsJunction(graph, head);
}

double meanCoverage(const DeBruijnGraph& graph, const std::vector<Kmer>& path) {
    std::uint64_t sum = 0;
    for (const Kmer& kmer : path)
        sum += graph.coverage(kmer);
    return static_cast<double>(sum) / static_cast<double>(path.size());
}

// Average coverage of the best-supported *other* path that meets this tip at
// its junction. Only call this for a path that isTip() accepted.
double strongestCompetitor(const DeBruijnGraph& graph,
                           const std::vector<Kmer>& path,
                           std::size_t self,
                           const std::unordered_map<std::uint64_t, std::size_t>& pathOf,
                           const std::vector<double>& coverage) {
    const Kmer& head = path.front();
    const Kmer& tail = path.back();
    bool headIsDeadEnd = graph.predecessors(head).empty();

    std::vector<Kmer> others;   // k-mers where the competing paths begin or end
    if (headIsDeadEnd) {
        std::vector<Kmer> after = graph.successors(tail);
        if (after.size() >= 2) {
            others = after;
        } else {
            for (const Kmer& p : graph.predecessors(after[0]))
                if (p.canonical() != tail.canonical())
                    others.push_back(p);
        }
    } else {
        std::vector<Kmer> before = graph.predecessors(head);
        if (before.size() >= 2) {
            others = before;
        } else {
            for (const Kmer& s : graph.successors(before[0]))
                if (s.canonical() != head.canonical())
                    others.push_back(s);
        }
    }

    double best = 0.0;
    for (const Kmer& other : others) {
        std::size_t index = pathOf.at(other.canonical().bits());
        if (index != self)
            best = std::max(best, coverage[index]);
    }
    return best;
}

}  // namespace

std::size_t TipRemover::simplify(DeBruijnGraph& graph) const {
    const std::size_t maxLength = (maxLength_ == 0) ? 2 * graph.k() : maxLength_;
    UnitigBuilder unitigs;
    std::size_t removedTotal = 0;

    while (true) {
        std::vector<std::vector<Kmer>> paths = unitigs.paths(graph);

        // Which path every node belongs to, and every path's average coverage.
        std::unordered_map<std::uint64_t, std::size_t> pathOf;
        std::vector<double> coverage;
        for (std::size_t i = 0; i < paths.size(); ++i) {
            coverage.push_back(meanCoverage(graph, paths[i]));
            for (const Kmer& kmer : paths[i])
                pathOf[kmer.canonical().bits()] = i;
        }

        // Short paths are the candidates, weakest (lowest coverage) first.
        std::vector<std::pair<double, std::size_t>> candidates;   // (coverage, index)
        for (std::size_t i = 0; i < paths.size(); ++i) {
            std::size_t lengthInLetters = paths[i].size() + graph.k() - 1;
            if (lengthInLetters < maxLength)
                candidates.emplace_back(coverage[i], i);
        }
        std::stable_sort(candidates.begin(), candidates.end(),
                         [](const auto& a, const auto& b) { return a.first < b.first; });

        std::size_t removedThisRound = 0;
        for (const auto& candidate : candidates) {
            const std::vector<Kmer>& path = paths[candidate.second];
            // Checked against the current graph, because earlier removals
            // in this round may have changed the neighbourhood.
            if (!isTip(graph, path.front(), path.back()))
                continue;
            double competitor = strongestCompetitor(graph, path, candidate.second, pathOf, coverage);
            if (competitor < candidate.first)
                continue;                           // this path is the better supported one
            for (const Kmer& kmer : path)
                graph.removeNode(kmer);
            removedThisRound += path.size();
        }
        if (removedThisRound == 0)
            break;
        removedTotal += removedThisRound;
    }
    return removedTotal;
}

}  // namespace assembler