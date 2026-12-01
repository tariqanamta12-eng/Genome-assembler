#pragma once
#include <stdexcept>

namespace assembler {

// Base class for every error our assembler throws on purpose.
class AssemblerError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// Thrown when an input file is missing or badly formatted.
class ParseError : public AssemblerError {
public:
    using AssemblerError::AssemblerError;
};

}  // namespace assembler