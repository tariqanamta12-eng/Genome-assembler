#include <iostream>
#include <string>
#include "assembler/core/errors.hpp"
#include "assembler/core/Kmer.hpp"
#include "assembler/core/Fastqparser.hpp"

int main(int argc, char** argv) {
    std::string input, output = "contigs.fasta";
    std::size_t k = 31;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "-k" && i + 1 < argc)      k = std::stoul(argv[++i]);
        else if (a == "-o" && i + 1 < argc) output = argv[++i];
        else                                input = a;
    }

    if (input.empty()) {
        std::cerr << "Usage: assembler reads.fastq [-k 31] [-o contigs.fasta]\n";
        return 1;
    }

    try {
        assembler::FastqParser parser(input);
        std::size_t reads = 0, bases = 0;
        while (auto read = parser.next()) {
            ++reads;
            bases += read->length();
        }
        std::cout << "Loaded " << reads << " reads, " << bases << " bases total\n";
    } catch (const assembler::AssemblerError& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    std::cout << "[stub] k=" << k << " output=" << output << "\n";
    std::cout << "[stub] Assembly pipeline not implemented yet.\n";
    return 0;
}