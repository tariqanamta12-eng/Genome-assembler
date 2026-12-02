#pragma once
#include <cstddef>
#include "assembler/core/DeBruijnGraph.hpp"

namespace assembler {

// Abstract base class: "anything that can clean errors out of a graph".
class GraphSimplifier {
public:
    virtual ~GraphSimplifier() = default;

    // Cleans the graph in place. Returns how many k-mers were removed.
    virtual std::size_t simplify(DeBruijnGraph& graph) const = 0;
};

}  // namespace assembler