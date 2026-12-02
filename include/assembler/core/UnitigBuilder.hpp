#pragma once
#include <vector>
#include "assembler/core/ContigBuilder.hpp"
#include "assembler/core/Kmer.hpp"

namespace assembler {

// Builds unitigs: the longest paths in the graph that never branch.
// A path stops wherever a k-mer has two or more successors, or the next
// k-mer has two or more predecessors. Contigs are returned longest first,
// named contig_1, contig_2, ... Each contig is written on one of the two
// DNA strands (either is valid).
class UnitigBuilder : public ContigBuilder {
public:
    std::vector<Contig> build(const DeBruijnGraph& graph) const override;

    // The same unitigs, but as lists of k-mers (in walking order), longest first.
    // Every node of the graph is in exactly one path.
    std::vector<std::vector<Kmer>> paths(const DeBruijnGraph& graph) const;
};

}  // namespace assembler