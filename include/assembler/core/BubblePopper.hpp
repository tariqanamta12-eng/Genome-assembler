
#pragma once

#include <cstddef>

#include "assembler/core/GraphSimplifier.hpp"

namespace assembler {

// A bubble consists of parallel short paths that leave the same k-mer
// and rejoin at a common k-mer.
class BubblePopper : public GraphSimplifier {
public:
    // 0 means use 3 * k.
    explicit BubblePopper(std::size_t maxLength = 0)
        : maxLength_(maxLength) {}

    std::size_t simplify(DeBruijnGraph& graph) const override;

private:
    std::size_t maxLength_;
};

} // namespace assembler
