#include <algorithm>
#include <cstdint>
#include <exception>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include "assembler/core/AssemblyStats.hpp"
#include "assembler/core/ContigBuilder.hpp"
#include "assembler/core/DeBruijnGraph.hpp"
#include "assembler/core/errors.hpp"
#include "assembler/core/FastaWriter.hpp"
#include "assembler/core/Fastqparser.hpp"
#include "assembler/core/GraphSimplifier.hpp"
#include "assembler/core/KmerCounter.hpp"
#include "assembler/core/TipRemover.hpp"
#include "assembler/core/UnitigBuilder.hpp"

int main(int argc, char** argv) {
    std::string input, output = "contigs.fasta";
    std::size_t k = 31;
    std::size_t tipLength = 0;          // 0 = use 2 * k
    std::size_t minContig = 0;          // 0 = use 2 * k
    std::uint32_t minCount = 3;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "-k" && i + 1 < argc)      k = std::stoul(argv[++i]);
        else if (a == "-c" && i + 1 < argc) minCount = static_cast<std::uint32_t>(std::stoul(argv[++i]));
        else if (a == "-t" && i + 1 < argc) tipLength = std::stoul(argv[++i]);
        else if (a == "-m" && i + 1 < argc) minContig = std::stoul(argv[++i]);
        else if (a == "-o" && i + 1 < argc) output = argv[++i];
        else                                input = a;
    }

    if (input.empty()) {
        std::cerr << "Usage: assembler reads.fastq [-k 31] [-c 3] [-t tip_length] [-m min_contig] [-o contigs.fasta]\n";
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

        // Both steps are used through abstract base classes.
        std::unique_ptr<assembler::ContigBuilder> builder =
            std::make_unique<assembler::UnitigBuilder>();
        std::unique_ptr<assembler::GraphSimplifier> tipRemover =
            std::make_unique<assembler::TipRemover>(tipLength);

        std::cout << "Contigs before cleaning: " << builder->build(graph).size() << "\n";

        std::size_t tipKmers = tipRemover->simplify(graph);
        std::cout << "Tip removal: removed " << tipKmers << " k-mers -> "
                  << graph.nodeCount() << " nodes, " << graph.edgeCount() << " edges\n";

        auto contigs = builder->build(graph);

        // Drop very short leftovers (usually isolated error fragments).
        const std::size_t keepLength = (minContig == 0) ? 2 * k : minContig;
        std::size_t before = contigs.size();
        contigs.erase(std::remove_if(contigs.begin(), contigs.end(),
                                     [keepLength](const assembler::Contig& c) {
                                         return c.length() < keepLength;
                                     }),
                      contigs.end());
        std::cout << "Dropped " << (before - contigs.size()) << " contigs shorter than "
                  << keepLength << " bp\n";

        assembler::FastaWriter writer(output);
        writer.write(contigs);
        std::cout << "Contigs written to " << output << "\n\n";

        assembler::AssemblyStats stats(contigs);
        stats.print(std::cout);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}