#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <utility>
#include <vector>

namespace es {

using u64 = uint64_t;
using u32 = uint32_t;
namespace fs = std::filesystem;

inline constexpr char bases[] = "ACGT";
inline constexpr auto base_code = [] {
    std::array<uint8_t, 256> codes{};
    codes.fill(4);
    for (int i = 0; i < 4; ++i) {
        codes[uint8_t(bases[i])] = i;
        codes[uint8_t(bases[i] + ('a' - 'A'))] = i;
    }
    return codes;
}();

inline u64 mix(u64 x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline u64 revcomp(u64 x, int k) {
    x = ((x & 0x3333333333333333ULL) << 2) | ((x >> 2) & 0x3333333333333333ULL);
    x = ((x & 0x0f0f0f0f0f0f0f0fULL) << 4) | ((x >> 4) & 0x0f0f0f0f0f0f0f0fULL);
    return (~__builtin_bswap64(x)) >> (64 - k * 2);
}

inline std::string reverse_sequence(std::string_view s) {
    std::string result(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        const int b = base_code[uint8_t(s[i])];
        if (b < 4) result[s.size() - i - 1] = bases[b ^ 3];
    }
    return result;
}

inline u64 encode(std::string_view s) {
    u64 x = 0;
    for (const unsigned char c : s) x = (x << 2) | base_code[c];
    return x;
}

inline std::string decode(u64 x, int k) {
    std::string result(k, 'A');
    for (int i = k - 1; i >= 0; --i, x >>= 2) result[i] = bases[x & 3];
    return result;
}

template <class Fn> void parallel(unsigned threads, size_t n, Fn fn) {
    threads = std::max(1u, unsigned(std::min<size_t>(threads, n)));
    std::atomic<size_t> next{0};
    std::mutex error_lock;
    std::exception_ptr error;
    auto worker = [&](unsigned t) {
        try {
            while (true) {
                const size_t i = next.fetch_add(1, std::memory_order_relaxed);
                if (i >= n) break;
                fn(t, i);
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(error_lock);
            if (!error) error = std::current_exception();
            next.store(n, std::memory_order_relaxed);
        }
    };
    std::vector<std::thread> pool;
    for (unsigned t = 1; t < threads; ++t) pool.emplace_back(worker, t);
    worker(0);
    for (auto& t : pool) t.join();
    if (error) std::rethrow_exception(error);
}

struct Sample {
    std::string name, tech;
    std::vector<fs::path> files;
};

class Fastq {
public:
    explicit Fastq(const fs::path& path);
    ~Fastq();
    Fastq(const Fastq&) = delete;
    Fastq& operator=(const Fastq&) = delete;
    bool read(std::string& sequence, std::string* quality = nullptr);
private:
    bool line(std::string& s);
    std::string path_;
    FILE* file_ = nullptr;
    void* gz_ = nullptr;
    bool pipe_ = false, eof_ = false;
    std::vector<char> buffer_;
    size_t pos_ = 0, end_ = 0;
    std::string header_, scratch_;
};

void trim_read(std::string& sequence, std::string& quality);
std::vector<Sample> manifest(const fs::path& file);

struct ReadStats {
    u64 bases = 0, reads = 0;
};

struct Read {
    std::string sequence, quality;
    u32 overlap = 0;
};
using ReadBatch = std::vector<Read>;
using BatchConsumer = std::function<void(unsigned, ReadBatch&)>;
ReadStats read_batches(const Sample& sample, unsigned threads, bool trim,
                       const BatchConsumer& consume, bool keep_quality = false, bool paired = false);

class Fasta {
public:
    explicit Fasta(const fs::path& path);
    void write(std::string_view sample, std::string_view sequence);
    void finish() { output_.flush(); }
    u64 count() const { return count_; }
private:
    std::ofstream output_;
    u64 count_ = 0;
};

class Scratch {
public:
    Scratch();
    ~Scratch();
    const fs::path& path() const { return path_; }
private:
    fs::path path_;
};

void short_assembly(const Sample& sample, Fasta& output, unsigned threads, const fs::path& scratch);
void long_assembly(const Sample& sample, Fasta& output, unsigned threads, const fs::path& scratch);

}  // namespace es
