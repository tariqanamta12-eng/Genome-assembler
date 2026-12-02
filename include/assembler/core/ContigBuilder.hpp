#pragma once
#include <vector>
#include "assembler/core/Contig.hpp"
#include "assembler/core/DeBruijnGraph.hpp"

namespace assembler {

// Abstract base class: "anything that can turn a graph into contigs".
// Different strategies (unitigs now, smarter ones later) can be swapped in.
class ContigBuilder {
public:
    virtual ~ContigBuilder() = default;
    virtual std::vector<Contig> build(const DeBruijnGraph& graph) const = 0;
};

}  // namespace assembler