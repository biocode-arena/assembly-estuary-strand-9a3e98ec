#include "common.hpp"

#include <charconv>
#include <iostream>

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: run.sh <manifest.tsv> <out.fa> <threads>\n";
        return 2;
    }
    try {
        unsigned threads = 0;
        const std::string_view value(argv[3]);
        const auto end = value.data() + value.size();
        const auto parsed = std::from_chars(value.data(), end, threads);
        if (parsed.ec != std::errc() || parsed.ptr != end || !threads)
            throw std::runtime_error("thread count must be a positive integer");
        threads = std::min(threads, 256u);
        const auto samples = es::manifest(std::filesystem::absolute(argv[1]));
        const es::Scratch scratch;
        es::Fasta output(argv[2]);
        for (const auto& sample : samples) {
            const auto before = output.count();
            std::cerr << "assembling " << sample.name << " (" << sample.tech << ")\n";
            if (sample.tech == "illumina") es::short_assembly(sample, output, threads, scratch.path());
            else es::long_assembly(sample, output, threads, scratch.path());
            std::cerr << output.count() - before << " contigs written for " << sample.name << '\n';
        }
        output.finish();
        return output.count() ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << "Estuary Strand: " << error.what() << '\n';
        return 1;
    }
}
