#pragma once
#include "common.hpp"

namespace es {

int paired_overlap(std::string_view forward, std::string_view reverse_mate);
bool overlapping_library(const Sample& sample);
void correct_mates(Read& first, Read& second);
Read merge_mates(const Read& first, const Read& second);

class ReadCache {
public:
    ReadCache(const fs::path& scratch, unsigned threads);
    ~ReadCache();
    void append(unsigned t, const ReadBatch& reads);
    void close();
    void distribute(unsigned threads, const BatchConsumer& consume) const;
private:
    std::vector<fs::path> paths_;
    std::vector<std::FILE*> streams_;
    std::vector<std::vector<uint8_t>> buffers_;
};

}  // namespace es
