#include <cstdint>
#include <exception>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include "assembler/core/ContigBuilder.hpp"
#include "assembler/core/DeBruijnGraph.hpp"
#include "assembler/core/errors.hpp"
#include "assembler/core/FastaWriter.hpp"
#include "assembler/core/Fastqparser.hpp"
#include "assembler/core/KmerCounter.hpp"
#include "assembler/core/UnitigBuilder.hpp"

int main(int argc, char** argv) {
    std::string input, output = "contigs.fasta";
    std::size_t k = 31;
    std::uint32_t minCount = 3;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "-k" && i + 1 < argc)      k = std::stoul(argv[++i]);
        else if (a == "-c" && i + 1 < argc) minCount = static_cast<std::uint32_t>(std::stoul(argv[++i]));
        else if (a == "-o" && i + 1 < argc) output = argv[++i];
        else                                input = a;
    }

    if (input.empty()) {
        std::cerr << "Usage: assembler reads.fastq [-k 31] [-c 3] [-o contigs.fasta]\n";
        return 1;
    }

    try {
        assembler::KmerCounter counter(k);
        assembler::FastqParser parser(input);

        std::size_t reads = 0, bases = 0;
        while (auto read = parser.next()) {
            ++reads;
            bases += read->length();
            counter.addRead(*read);
        }

        std::cout << "Loaded " << reads << " reads, " << bases << " bases total\n";
        std::cout << "Total " << k << "-mers counted : " << counter.totalKmers() << "\n";
        std::cout << "Distinct canonical k-mers: " << counter.distinctKmers() << "\n";

        // Save the histogram so Python can plot it.
        std::ofstream hist("kmer_histogram.tsv");
        hist << "count\tnum_kmers\n";
        for (const auto& entry : counter.histogram())
            hist << entry.first << '\t' << entry.second << '\n';
        std::cout << "Histogram written to kmer_histogram.tsv\n";

        std::size_t removed = counter.removeBelow(minCount);
        std::cout << "Removed " << removed << " k-mers seen fewer than " << minCount
                  << " times -> " << counter.distinctKmers() << " kept\n";

        // The graph takes over the filtered counter (std::move = no copy).
        assembler::DeBruijnGraph graph(std::move(counter));
        std::cout << "De Bruijn graph: " << graph.nodeCount() << " nodes, "
                  << graph.edgeCount() << " edges\n";

        // Use the builder through the abstract base class.
        std::unique_ptr<assembler::ContigBuilder> builder =
            std::make_unique<assembler::UnitigBuilder>();
        auto contigs = builder->build(graph);

        std::size_t totalLength = 0, longest = 0;
        for (const auto& contig : contigs) {
            totalLength += contig.length();
            if (contig.length() > longest)
                longest = contig.length();
        }

        assembler::FastaWriter writer(output);
        writer.write(contigs);

        std::cout << "Contigs: " << contigs.size() << " | total length: " << totalLength
                  << " bp | longest: " << longest << " bp\n";
        std::cout << "Contigs written to " << output << "\n";
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}