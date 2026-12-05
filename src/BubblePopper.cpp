#include "assembler/core/BubblePopper.hpp"

#include <algorithm>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

#include "assembler/core/UnitigBuilder.hpp"

namespace assembler {

namespace {

using Key = std::pair<std::uint64_t, std::uint64_t>;

// Describes where a path is attached: the k-mer just before it and the k-mer
// just after it. Two paths of one bubble can be written on opposite strands,
// so the key is worked out for both strands and the smaller one is used.
Key attachmentKey(const Kmer& before, const Kmer& after) {
    const Key forward{before.bits(), after.bits()};

    const Key reverse{
        after.reverseComplement().bits(),
        before.reverseComplement().bits()
    };

    return std::min(forward, reverse);
}

// Average number of times the k-mers of a path were seen in the reads.
double meanCoverage(const DeBruijnGraph& graph, const std::vector<Kmer>& path) {
    std::uint64_t total = 0;

    for (const Kmer& kmer : path) {
        total += graph.coverage(kmer);
    }

    return static_cast<double>(total) /
           static_cast<double>(path.size());
}

// Groups the short paths that have exactly one k-mer before and one after.
// Only groups with two or more paths are returned: those are the bubbles.
// Each group is a list of indexes into `paths`.
std::map<Key, std::vector<std::size_t>> findBubbles(
    const DeBruijnGraph& graph,
    const std::vector<std::vector<Kmer>>& paths,
    std::size_t maxLength) {

    std::map<Key, std::vector<std::size_t>> groups;

    for (std::size_t i = 0; i < paths.size(); ++i) {
        const std::size_t lengthInLetters =
            paths[i].size() + graph.k() - 1;

        if (lengthInLetters >= maxLength) {
            continue;  // too long to be a bubble path
        }

        const auto before = graph.predecessors(paths[i].front());
        const auto after = graph.successors(paths[i].back());

        if (before.size() != 1 || after.size() != 1) {
            continue;  // not attached on both sides
        }

        groups[attachmentKey(before[0], after[0])].push_back(i);
    }

    // A lone path is not a bubble.
    for (auto it = groups.begin(); it != groups.end();) {
        if (it->second.size() < 2) {
            it = groups.erase(it);
        } else {
            ++it;
        }
    }

    return groups;
}

}  // namespace

std::size_t BubblePopper::effectiveMaxLength(
    const DeBruijnGraph& graph) const {
    return maxLength_ == 0 ? 3 * graph.k() : maxLength_;
}

std::size_t BubblePopper::countBubbles(
    const DeBruijnGraph& graph) const {
    const auto paths = UnitigBuilder().paths(graph);
    const auto groups = findBubbles(
        graph, paths, effectiveMaxLength(graph));

    return groups.size();
}

std::size_t BubblePopper::simplify(DeBruijnGraph& graph) const {
    const std::size_t maxLength = effectiveMaxLength(graph);

    UnitigBuilder unitigs;
    std::size_t removedTotal = 0;

    // Popping one bubble can expose another, so repeat until none are left.
    while (true) {
        const auto paths = unitigs.paths(graph);
        const auto bubbles = findBubbles(graph, paths, maxLength);

        std::size_t removedThisRound = 0;

        for (const auto& bubble : bubbles) {
            const auto& members = bubble.second;

            // Find the path with the highest mean coverage.
            std::size_t best = members[0];
            double bestCoverage = meanCoverage(graph, paths[best]);

            for (const std::size_t index : members) {
                const double coverage = meanCoverage(graph, paths[index]);

                if (coverage > bestCoverage) {
                    best = index;
                    bestCoverage = coverage;
                }
            }

            // Remove every path except the best-supported path.
            for (const std::size_t index : members) {
                if (index == best) {
                    continue;
                }

                for (const Kmer& kmer : paths[index]) {
                    graph.removeNode(kmer);
                }

                removedThisRound += paths[index].size();
            }
        }

        if (removedThisRound == 0) {
            break;
        }

        removedTotal += removedThisRound;
    }

    return removedTotal;
}

}  // namespace assembler