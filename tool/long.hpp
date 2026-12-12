#pragma once
#include "common.hpp"

namespace es {

constexpr u32 no_read = std::numeric_limits<u32>::max();

struct ReadView {
    const uint8_t* data = nullptr;
    u32 length = 0;

    unsigned base(size_t pos, bool reverse = false) const {
        if (reverse) pos = length - pos - 1;
        return ((data[pos / 4] >> (2 * (pos & 3))) & 3) ^ (reverse ? 3 : 0);
    }

    u64 word(size_t pos, unsigned k, bool reverse = false) const {
        if (reverse) pos = length - pos - k;
        u64 w;
        std::memcpy(&w, data + pos / 4, sizeof(w));
        const u64 mask = (u64(1) << (2 * k)) - 1;
        w = (w >> (2 * (pos & 3))) & mask;
        return (reverse ? w : revcomp(w, k)) ^ mask;
    }

    void append(std::string& dest, u32 first, u32 last, bool reverse) const {
        const size_t n = dest.size();
        dest.resize(n + last - first);
        for (u32 i = first; i < last; ++i) dest[n + i - first] = bases[base(i, reverse)];
    }
};

class ReadStore {
public:
    explicit ReadStore(unsigned threads) : arenas_(threads) {}
    void append(unsigned worker, std::string_view sequence);
    void finish();
    ReadView operator[](u32 id) const { return reads_[id]; }
    size_t size() const { return reads_.size(); }
private:
    struct Arena {
        std::vector<std::unique_ptr<uint8_t[]>> blocks;
        std::vector<ReadView> reads;
        size_t used = 0, capacity = 0;
    };
    std::vector<Arena> arenas_;
    std::vector<ReadView> reads_;
};

struct LongParams {
    explicit LongParams(bool nanopore, bool noisy = false)
        : ont(nanopore), rough(ont && noisy), seed_k(rough ? 13 : ont ? 15 : 21),
          density(rough ? 7 : ont ? 10 : 30),
          end_window(rough ? 2850 : ont ? 2300 : 1700),
          min_overlap(rough ? 1370 : ont ? 1050 : 850),
          min_read(ont ? 1250 : 1000), verify_k(rough ? 9 : ont ? 11 : 16),
          verify_stride(ont ? 430 : 380), start_slop(rough ? 86 : ont ? 65 : 26) {}
    bool ont, rough;
    unsigned seed_k, density, end_window, min_overlap, min_read, verify_k, verify_stride, start_slop;
};

class PositionIndex {
public:
    void reset(size_t words) {
        const size_t size = std::bit_ceil(std::max<size_t>(1024, words * 2));
        slots_.resize(size);
        std::fill(slots_.begin(), slots_.end(), 0);
        mask_ = size - 1;
    }

    void add(u32 key, u32 pos) {
        size_t slot = hash(key);
        const u64 value = (u64(key) << 32) | (pos + 1);
        unsigned seen = 0;
        while (slots_[slot]) {
            if (u32(slots_[slot] >> 32) == key && ++seen == 6) return;
            slot = (slot + 1) & mask_;
        }
        slots_[slot] = value;
    }

    int nearest(u32 key, int expect, int slack, int lower = 0) const {
        size_t slot = hash(key);
        int best = -1;
        int dist = slack + 1;
        while (const u64 value = slots_[slot]) {
            const int pos = int(u32(value) - 1);
            if ((value >> 32) == key && pos >= lower) {
                const int difference = std::abs(pos - expect);
                if (difference < dist) {
                    best = pos;
                    dist = difference;
                    if (!dist) break;
                }
            }
            slot = (slot + 1) & mask_;
        }
        return best;
    }

private:
    size_t hash(u32 key) const {
        key ^= key >> 16;
        key *= 0x85ebca6bU;
        key ^= key >> 13;
        return key & mask_;
    }

    std::vector<u64> slots_;
    size_t mask_ = 0;
};

struct LongSupport {
    int64_t start;
    u32 handle;
};

std::string polish_long_tile(std::string_view draft, int64_t start, size_t first, size_t last,
                             const ReadStore& reads, const std::vector<LongSupport>& support,
                             const LongParams& p);

std::string correct_long_read(std::string_view draft, const ReadStore& reads,
                              const std::vector<LongSupport>& support, const LongParams& p);

}  // namespace es
