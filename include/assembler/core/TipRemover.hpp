#pragma once
#include <cstddef>
#include "assembler/core/GraphSimplifier.hpp"

namespace assembler {

// Removes "tips": short dead-end branches. A sequencing error near the start
// or end of a read creates a few wrong k-mers that hang off the real path
// like a twig. A path is removed when
//   - one end is a dead end and the other end is joined to a junction,
//   - it is shorter than maxLength letters, and
//   - a competing path at that junction has at least as much coverage.
// The last rule protects real sequence: the first few letters of a genome
// look like a tip too, but they are better supported than the branches
// that follow them. Weakest tips are removed first, and the remover repeats
// until no more tips are found.
class TipRemover : public GraphSimplifier {
public:
    // maxLength is in letters. 0 means "use 2 * k" (a common default).
    explicit TipRemover(std::size_t maxLength = 0) : maxLength_(maxLength) {}

    std::size_t simplify(DeBruijnGraph& graph) const override;

private:
    std::size_t maxLength_;
};

}  // namespace assembler