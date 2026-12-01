#pragma once
#include <optional>
#include "assembler/core/Read.hpp"

namespace assembler {

// Abstract base class: "anything that can hand me reads, one at a time".
class FileParser {
public:
    virtual ~FileParser() = default;

    // Returns the next read, or std::nullopt when the file is finished.
    virtual std::optional<Read> next() = 0;
};

}  // namespace assembler