#pragma once
#include "short_reads.hpp"

namespace es {

constexpr u32 no_segment = std::numeric_limits<u32>::max();

struct ShortSegment {
    std::string sequence;
    float depth;
    std::array<std::array<u32, 4>, 2> exits{{
        {no_segment, no_segment, no_segment, no_segment},
        {no_segment, no_segment, no_segment, no_segment},
    }};
};

std::vector<std::string> link_short_segments(std::vector<ShortSegment> segments, const Sample& sample,
                                             unsigned threads, unsigned read_length, int k,
                                             const ReadCache* cache);

}  // namespace es
