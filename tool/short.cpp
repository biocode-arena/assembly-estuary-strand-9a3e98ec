#include "short_link.hpp"

#include <cmath>
#include <iostream>
#include <queue>

namespace es {
namespace {

constexpr size_t shard_count = 256;
constexpr size_t no_slot = std::numeric_limits<size_t>::max();
constexpr u64 count_mask = (u64(1) << 58) - 1;
constexpr int residue_bits = 50;
constexpr u64 residue_mask = (u64(1) << residue_bits) - 1;
constexpr u64 depth_mask = u64(31) << residue_bits;
constexpr u64 depth_mark = u64(1) << 55;
constexpr unsigned shallow_count = 7;
constexpr u64 factor1 = 0xbf58476d1ce4e5b9ULL, factor2 = 0x94d049bb133111ebULL;

constexpr u64 inverse_mod_power_two(u64 n) {
    u64 inverse = 1;
    for (int i = 0; i < 6; ++i) inverse *= 2 - n * inverse;
    return inverse;
}

inline u64 shuffle(u64 key) {
    key = ((key ^ (key >> 25)) * factor1) & count_mask;
    key = ((key ^ (key >> 24)) * factor2) & count_mask;
    return key ^ (key >> 27);
}

inline u64 unshuffle(u64 key) {
    key = ((key ^ (key >> 27) ^ (key >> 54)) * inverse_mod_power_two(factor2)) & count_mask;
    key = ((key ^ (key >> 24) ^ (key >> 48)) * inverse_mod_power_two(factor1)) & count_mask;
    return key ^ (key >> 25) ^ (key >> 50);
}

struct Parameters {
    int k = 29;
    int m = 11;
    int minimum_count = 2;
    int shift() const { return 2 * (k - 1); }
    u64 mask() const { return (u64(1) << (2 * k)) - 1; }
};

class Files {
public:
    Files(const fs::path& scratch, size_t bins, std::string prefix = "") : locks_(bins), raw_(bins), solids_(bins) {
        for (size_t i = 0; i < bins; ++i) {
            raw_[i] = scratch / (prefix + "raw." + std::to_string(i));
            solids_[i] = scratch / (prefix + "solid." + std::to_string(i));
        }
    }

    size_t size() const { return raw_.size(); }
    const fs::path& raw(size_t i) const { return raw_[i]; }
    const fs::path& solids(size_t i) const { return solids_[i]; }

    void append(size_t bin, std::vector<uint8_t>& data) {
        if (data.empty()) return;
        const std::lock_guard<std::mutex> lock(locks_[bin]);
        std::FILE* output = std::fopen(raw_[bin].c_str(), "ab");
        if (!output) throw std::runtime_error("cannot open k-mer partition");
        const size_t n = std::fwrite(data.data(), 1, data.size(), output);
        if (std::fclose(output) || n != data.size()) throw std::runtime_error("cannot write k-mer partition");
        data.clear();
    }

private:
    std::vector<std::mutex> locks_;
    std::vector<fs::path> raw_, solids_;
};

class Partitioner {
public:
    Partitioner(const Parameters& p, Files& files) : p_(p), files_(files), data_(files.size()) {}

    void read(std::string_view seq) {
        codes_.resize(seq.size());
        for (size_t i = 0; i < seq.size(); ++i) codes_[i] = base_code[uint8_t(seq[i])];
        size_t start = 0;
        while (start < seq.size()) {
            size_t end = start;
            while (end < seq.size() && codes_[end] < 4) ++end;
            if (end - start >= size_t(p_.k)) segment(codes_.data() + start, end - start);
            start = end + 1;
        }
    }

    void flush() {
        for (size_t i = 0; i < data_.size(); ++i) files_.append(i, data_[i]);
    }

private:
    void record(size_t bin, u64 first, const uint8_t* extra, size_t n,
                unsigned before, unsigned after) {
        first |= (u64(before) << 58) | (u64(after) << 61);
        auto& buffer = data_[bin];
        const size_t pos = buffer.size();
        buffer.resize(pos + 9 + (n + 3) / 4);
        std::memcpy(buffer.data() + pos, &first, 8);
        buffer[pos + 8] = uint8_t(n);
        for (size_t i = 0; i < n; ++i) buffer[pos + 9 + i / 4] |= extra[i] << ((i & 3) * 2);
        if (buffer.size() >= (1 << 15)) files_.append(bin, buffer);
    }

    void segment(const uint8_t* seq, size_t n) {
        const int k = p_.k, m = p_.m, span = k - m;
        const u64 mask = p_.mask(), mm = (u64(1) << (2 * m)) - 1;
        u64 x = 0, a = 0, b = 0, first = 0;
        size_t first_end = 0, last_bin = 0;
        std::array<u32, 32> ranks{};
        u32 best_rank = std::numeric_limits<u32>::max();
        size_t best_pos = 0;
        for (int i = 0; i < m - 1; ++i) {
            x = (x << 2) | seq[i];
            a = x;
            b = (b >> 2) | (u64(seq[i] ^ 3) << (2 * (m - 1)));
        }
        for (size_t i = m - 1; i < n; ++i) {
            const unsigned c = seq[i];
            x = ((x << 2) | c) & mask;
            a = ((a << 2) | c) & mm;
            b = (b >> 2) | (u64(c ^ 3) << (2 * (m - 1)));
            const u32 rank = u32(mix(std::min(a, b) + 0x9e3779b97f4a7c15ULL));
            ranks[i & 31] = rank;
            if (rank <= best_rank) {
                best_rank = rank;
                best_pos = i;
            } else if (i - best_pos > size_t(span)) {
                best_rank = rank;
                best_pos = i;
                for (size_t j = i - span; j < i; ++j) {
                    if (ranks[j & 31] < best_rank) {
                        best_rank = ranks[j & 31];
                        best_pos = j;
                    }
                }
            }
            if (i + 1 < size_t(k)) continue;
            const size_t bin = best_rank & (files_.size() - 1);
            if (i + 1 == size_t(k)) {
                first = x;
                first_end = i;
                last_bin = bin;
            } else if (bin != last_bin || i - first_end == 256) {
                record(last_bin, first, seq + first_end + 1, i - first_end - 1,
                       first_end >= size_t(k) ? seq[first_end - k] : 4, c);
                first = x;
                first_end = i;
                last_bin = bin;
            }
        }
        record(last_bin, first, seq + first_end + 1, n - first_end - 1,
               first_end >= size_t(k) ? seq[first_end - k] : 4, 4);
    }

    Parameters p_;
    Files& files_;
    std::vector<std::vector<uint8_t>> data_;
    std::vector<uint8_t> codes_;
};

void sort_words(std::vector<u64>& words, std::vector<u64>& work, int bits) {
    if (words.size() < 4096) {
        std::sort(words.begin(), words.end(), [](u64 a, u64 b) { return (a & count_mask) < (b & count_mask); });
        return;
    }
    constexpr int digit_bits = 10, digits = 1 << digit_bits;
    constexpr int max_passes = 6;
    std::array<std::array<u32, digits>, max_passes> totals{};
    const int passes = (bits + digit_bits - 1) / digit_bits;
    std::array<unsigned, max_passes> masks{};
    for (int pass = 0; pass < passes; ++pass)
        masks[pass] = (1u << std::min(digit_bits, bits - pass * digit_bits)) - 1;
    for (const u64 w : words) {
        for (int pass = 0; pass < passes; ++pass) ++totals[pass][(w >> (pass * digit_bits)) & masks[pass]];
    }
    work.resize(words.size());
    for (int pass = 0; pass < passes; ++pass) {
        auto& offsets = totals[pass];
        u32 sum = 0;
        unsigned used = 0;
        for (auto& count : offsets) {
            const u32 old = count;
            used += old != 0;
            count = sum;
            sum += old;
        }
        if (used < 2) continue;
        const int shift = pass * digit_bits;
        const unsigned mask = masks[pass];
        for (u64 w : words) work[offsets[(w >> shift) & mask]++] = w;
        work.swap(words);
    }
}

using ShardSizes = std::array<size_t, shard_count>;

inline size_t shard_of(u64 hash) { return hash >> residue_bits; }

#pragma pack(push, 1)
struct Evidence {
    u64 word;
    uint8_t mask;
};
#pragma pack(pop)

static_assert(sizeof(Evidence) == 9);

inline unsigned complement_context(unsigned b) { return b < 4 ? b ^ 3 : 4; }

inline u64 with_context(u64 x, u64 y, unsigned before, unsigned after) {
    if (x < y) return x | (u64(before) << 58) | (u64(after) << 61);
    return y | (u64(complement_context(after)) << 58) | (u64(complement_context(before)) << 61);
}

inline uint8_t context_mask(u64 word) {
    const unsigned prev = (word >> 58) & 7, next = word >> 61;
    return uint8_t((prev < 4 ? 16u << (prev ^ 3) : 0) | (next < 4 ? 1u << next : 0));
}

struct SuperReader {
    explicit SuperReader(const fs::path& path)
        : input(std::fopen(path.c_str(), "rb"), &std::fclose) {
        if (input) buffer.resize(1 << 20);
    }

    bool next(u64& first, const uint8_t*& rest, unsigned& extensions) {
        if (!input) return false;
        constexpr unsigned largest_record = 73;
        if (end - pos < largest_record && !eof) {
            std::memmove(buffer.data(), buffer.data() + pos, end - pos);
            end -= pos;
            pos = 0;
            const size_t n = std::fread(buffer.data() + end, 1, buffer.size() - end, input.get());
            if (std::ferror(input.get())) throw std::runtime_error("cannot read packed k-mer partition");
            end += n;
            eof = std::feof(input.get());
        }
        if (end == pos) return false;
        if (end - pos < 9) throw std::runtime_error("incomplete packed k-mer partition");
        const auto* data = buffer.data() + pos;
        std::memcpy(&first, data, 8);
        extensions = data[8];
        rest = data + 9;
        pos += 9 + (extensions + 3) / 4;
        if (pos > end) throw std::runtime_error("truncated packed k-mer partition");
        return true;
    }

    std::unique_ptr<std::FILE, decltype(&std::fclose)> input;
    std::vector<uint8_t> buffer;
    size_t pos = 0, end = 0;
    bool eof = false;
};

std::vector<Evidence> collapse_depths(const std::vector<u64>& words, unsigned cutoff) {
    std::vector<Evidence> kept;
    for (size_t i = 0; i < words.size();) {
        const u64 key = words[i] & count_mask;
        size_t j = i + 1;
        unsigned mask = context_mask(words[i]);
        while (j < words.size() && (words[j] & count_mask) == key) mask |= context_mask(words[j++]);
        const size_t depth = j - i;
        if (depth >= cutoff)
            kept.push_back({key | (u64(std::min<size_t>(63, depth)) << 58), uint8_t(mask)});
        i = j;
    }
    return kept;
}

void save_run(const fs::path& path, const std::vector<Evidence>& words) {
    if (words.empty()) return;
    std::ofstream output(path, std::ios::binary);
    if (!output.write(reinterpret_cast<const char*>(words.data()), words.size() * sizeof(Evidence)))
        throw std::runtime_error("cannot write k-mer run");
}

void merge_runs(const std::vector<fs::path>& runs, const fs::path& destination, ShardSizes& counts, unsigned cutoff) {
    struct Item {
        Evidence evidence;
        size_t src;
        bool operator<(const Item& other) const {
            return (evidence.word & count_mask) > (other.evidence.word & count_mask);
        }
    };
    std::vector<std::unique_ptr<std::FILE, decltype(&std::fclose)>> streams;
    std::priority_queue<Item> pending;
    for (size_t i = 0; i < runs.size(); ++i) {
        streams.emplace_back(std::fopen(runs[i].c_str(), "rb"), &std::fclose);
        if (!streams.back()) throw std::runtime_error("cannot open counted k-mer run");
        Evidence w;
        if (fread_unlocked(&w, sizeof(w), 1, streams.back().get())) pending.push({w, i});
    }
    std::ofstream output(destination, std::ios::binary);
    std::array<Evidence, 4096> buffer;
    size_t used = 0;
    while (!pending.empty()) {
        const u64 key = pending.top().evidence.word & count_mask;
        unsigned depth = 0, mask = 0;
        do {
            auto item = pending.top();
            pending.pop();
            depth = std::min(63u, depth + unsigned(item.evidence.word >> 58));
            mask |= item.evidence.mask;
            Evidence w;
            auto* file = streams[item.src].get();
            if (fread_unlocked(&w, sizeof(w), 1, file)) pending.push({w, item.src});
            else if (std::ferror(file)) throw std::runtime_error("cannot read counted k-mer run");
        } while (!pending.empty() && (pending.top().evidence.word & count_mask) == key);
        if (depth < cutoff) continue;
        ++counts[shard_of(shuffle(key))];
        buffer[used++] = {key | (u64(depth) << 58), uint8_t(mask)};
        if (used == buffer.size()) {
            output.write(reinterpret_cast<const char*>(buffer.data()), used * sizeof(Evidence));
            used = 0;
        }
    }
    if (used) output.write(reinterpret_cast<const char*>(buffer.data()), used * sizeof(Evidence));
    if (!output) throw std::runtime_error("cannot merge k-mer runs");
    streams.clear();
    for (const auto& run : runs) fs::remove(run);
}

void count_partition(const Files& files, size_t bin, const Parameters& p, ShardSizes& counts) {
    SuperReader input(files.raw(bin));
    constexpr size_t max_words = 20 * 1024 * 1024;
    std::vector<u64> words, work;
    std::vector<fs::path> runs;

    auto spill = [&]() {
        sort_words(words, work, 2 * p.k);
        const auto path = fs::path(files.raw(bin).string() + ".run." + std::to_string(runs.size()));
        save_run(path, collapse_depths(words, 1));
        runs.push_back(path);
        words.clear();
    };

    const u64 mask = p.mask();
    const int shift = p.shift();
    u64 first;
    const uint8_t* extra;
    unsigned n;
    while (input.next(first, extra, n)) {
        u64 x = first & count_mask, y = revcomp(x, p.k);
        unsigned before = (first >> 58) & 7;
        auto extension = [&](unsigned j) { return (extra[j / 4] >> ((j & 3) * 2)) & 3u; };
        for (unsigned j = 0; j < n; ++j) {
            const unsigned b = extension(j);
            words.push_back(with_context(x, y, before, b));
            before = x >> shift;
            x = ((x << 2) | b) & mask;
            y = (y >> 2) | (u64(b ^ 3) << shift);
        }
        words.push_back(with_context(x, y, before, first >> 61));
        if (words.size() >= max_words) spill();
    }
    input.input.reset();
    fs::remove(files.raw(bin));
    if (!runs.empty()) {
        if (!words.empty()) spill();
        std::vector<u64>().swap(words);
        std::vector<u64>().swap(work);
        merge_runs(runs, files.solids(bin), counts, p.minimum_count);
    } else if (!words.empty()) {
        sort_words(words, work, 2 * p.k);
        const auto evidence = collapse_depths(words, p.minimum_count);
        for (const auto& v : evidence) ++counts[shard_of(shuffle(v.word & count_mask))];
        save_run(files.solids(bin), evidence);
    }
}

constexpr std::array<unsigned, 32> coverage_levels{
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
    16, 17, 18, 19, 20, 22, 24, 27, 30, 33, 37, 41, 46, 52, 58, 63
};

constexpr auto coverage_codes = [] {
    std::array<uint8_t, 64> codes{};
    unsigned level = 0;
    for (unsigned i = 0; i < codes.size(); ++i) {
        while (coverage_levels[level] < i) ++level;
        codes[i] = level;
    }
    return codes;
}();

unsigned packed_depth(u64 word) { return coverage_levels[(word >> residue_bits) & 31]; }

class Table {
public:
    explicit Table(const ShardSizes& sizes) : load_(make_load(sizes)) {
        for (size_t i = 0; i < shard_count; ++i) initialize(shards_[i], sizes[i], load_);
    }

    void insert(Evidence value) {
        const u64 hash = shuffle(value.word & count_mask);
        const u64 packed = (hash & residue_mask) | (u64(coverage_codes[value.word >> 58]) << residue_bits)
                           | (u64(value.mask) << 56);
        auto& shard = shards_[shard_of(hash)];
        size_t i = initial(hash, shard.cap);
        while (true) {
            std::atomic_ref<u64> word(shard.words[i]);
            u64 found = word.load(std::memory_order_relaxed);
            if (!found && word.compare_exchange_strong(found, packed, std::memory_order_relaxed)) return;
            if ((found & residue_mask) == (packed & residue_mask)) {
                word.fetch_or(packed & (u64(255) << 56), std::memory_order_relaxed);
                return;
            }
            if (++i == shard.cap) i = 0;
        }
    }

    void rescue(size_t s, const std::vector<Evidence>& keys) {
        auto& shard = shards_[s];
        const size_t n = shard.entries + keys.size();
        if (n > shard.cap * load_) {
            Shard expanded;
            initialize(expanded, n, load_);
            for (size_t i = 0; i < shard.cap; ++i) {
                const u64 value = shard.words[i];
                if (value) put(expanded, (u64(s) << residue_bits) | (value & residue_mask), value);
            }
            shard = std::move(expanded);
        } else {
            shard.entries = n;
        }
        for (const auto& key : keys) {
            const u64 hash = shuffle(key.word & count_mask);
            put(shard, hash, (hash & residue_mask) | (u64(1) << residue_bits) | (u64(key.mask) << 56));
        }
    }

    size_t find(u64 key, u64* packed = nullptr) const {
        const u64 hash = shuffle(key);
        const u64 fingerprint = hash & residue_mask;
        const size_t s = shard_of(hash);
        const auto& shard = shards_[s];
        if (!shard.cap) return no_slot;
        size_t i = initial(hash, shard.cap);
        while (true) {
            const u64 value = std::atomic_ref<u64>(shard.words[i]).load(std::memory_order_relaxed);
            if (!value) return no_slot;
            if ((value & residue_mask) == fingerprint) {
                if (packed) *packed = value;
                return value & depth_mask ? pack(s, i) : no_slot;
            }
            if (++i == shard.cap) i = 0;
        }
    }

    size_t finish_support(bool filter, unsigned threads) {
        ShardSizes removed{};
        parallel(threads, shard_count, [&](unsigned, size_t s) {
            auto& shard = shards_[s];
            for (size_t i = 0; i < shard.cap; ++i) {
                const u64 v = shard.words[i];
                if (!v) continue;
                const unsigned d = packed_depth(v);
                if (filter && d >= 2 && d <= shallow_count && !(v & depth_mark)) {
                    shard.words[i] = (v & residue_mask) | depth_mark;
                    ++removed[s];
                } else {
                    shard.words[i] = v & ~depth_mark;
                }
            }
        });
        for (size_t s = 0; s < shard_count; ++s) {
            auto& shard = shards_[s];
            offsets_[s + 1] = offsets_[s] + shard.cap;
        }
        return std::accumulate(removed.begin(), removed.end(), size_t(0));
    }

    void support(size_t slot) {
        std::atomic_ref<u64> value(shards_[slot >> 56].words[position(slot)]);
        if (!(value.load(std::memory_order_relaxed) & depth_mark))
            value.fetch_or(depth_mark, std::memory_order_relaxed);
    }

    struct Block {
        size_t start, size;
    };

    std::vector<Block> blocks(size_t span) const {
        std::vector<Block> result;
        for (size_t s = 0; s < shard_count; ++s)
            for (size_t i = 0; i < shards_[s].cap; i += span)
                result.push_back({pack(s, i), std::min(span, shards_[s].cap - i)});
        return result;
    }

    size_t size() const { return offsets_.back(); }
    size_t flat(size_t slot) const { return offsets_[slot >> 56] + position(slot); }
    u64 word(size_t slot) const { return shards_[slot >> 56].words[position(slot)]; }
    unsigned depth(size_t slot) const { return packed_depth(word(slot)); }
    unsigned links(size_t slot, bool reversed) const {
        return (word(slot) >> (reversed ? 60 : 56)) & 15;
    }
    u64 key(size_t slot, u64 value) const {
        return unshuffle(((slot >> 56) << residue_bits) | (value & residue_mask));
    }

    void add_extension(size_t slot, bool reverse, unsigned b) {
        if (b < 4) {
            std::atomic_ref<u64> dest(shards_[slot >> 56].words[position(slot)]);
            const u64 bit = u64(1) << ((reverse ? 60 : 56) + b);
            if (!(dest.load(std::memory_order_relaxed) & bit)) dest.fetch_or(bit, std::memory_order_relaxed);
        }
    }

    bool has_observed_extension(u64 x, u64 y, u64 value, const Parameters& p) const {
        return neighbors(x, y, p, (value >> (x > y ? 60 : 56)) & 15, false) != 0;
    }

    void link(size_t slot, const Parameters& p) {
        std::atomic_ref<u64> dest(shards_[slot >> 56].words[position(slot)]);
        const u64 value = dest.load(std::memory_order_relaxed);
        if (!(value & depth_mask)) return;
        const u64 word = key(slot, value), rev = revcomp(word, p.k);
        const unsigned front = neighbors(word, rev, p, (value >> 56) & 15, true);
        const unsigned back = neighbors(rev, word, p, (value >> 60) & 15, true);
        dest.store((value & ((u64(1) << 56) - 1)) | (u64(front | (back << 4)) << 56), std::memory_order_relaxed);
    }

    void reconnect(size_t slot, const Parameters& p) {
        std::atomic_ref<u64> dest(shards_[slot >> 56].words[position(slot)]);
        const u64 value = dest.load(std::memory_order_relaxed);
        if (!(value & depth_mask) || (((value >> 56) & 15) && (value >> 60))) return;
        u64 w = key(slot, value), r = revcomp(w, p.k);
        for (unsigned direction = 0; direction < 2; ++direction, std::swap(w, r)) {
            if ((value >> (direction ? 60 : 56)) & 15) continue;
            const auto options = neighbors(w, r, p, 15, false);
            if (std::popcount(options) != 1) continue;
            const unsigned b = std::countr_zero(options);
            const u64 next = ((w << 2) | b) & p.mask();
            const u64 rev = (r >> 2) | (u64(b ^ 3) << p.shift());
            u64 target_word = 0;
            const size_t target = find(std::min(next, rev), &target_word);
            const bool back = next < rev;
            if ((target_word >> (back ? 60 : 56)) & 15) continue;
            const auto inverse = neighbors(rev, next, p, 15, false);
            if (std::popcount(inverse) != 1) continue;
            add_extension(slot, direction, b);
            add_extension(target, back, std::countr_zero(inverse));
        }
    }

private:
    struct Shard {
        size_t cap = 0, entries = 0;
        std::unique_ptr<u64[]> words;
    };

    static double make_load(const ShardSizes& sizes) {
        const size_t n = std::accumulate(sizes.begin(), sizes.end(), size_t(0));
        return n < 100000000 ? 0.73 : n < 1300000000 ? 0.78 : 0.84;
    }

    static size_t pack(size_t s, size_t i) { return (s << 56) | i; }
    static size_t position(size_t slot) { return slot & ((size_t(1) << 56) - 1); }

    static size_t initial(u64 hash, size_t cap) { return (u64(u32(hash)) * cap) >> 32; }

    static void initialize(Shard& shard, size_t n, double load) {
        shard.entries = n;
        shard.cap = n ? size_t(n / load) + 64 : 0;
        if (shard.cap) shard.words = std::make_unique<u64[]>(shard.cap);
    }

    static void put(Shard& shard, u64 hash, u64 value) {
        size_t i = initial(hash, shard.cap);
        while (shard.words[i]) {
            if (++i == shard.cap) i = 0;
        }
        shard.words[i] = value;
    }

    unsigned neighbors(u64 x, u64 reverse, const Parameters& p, unsigned possible, bool reciprocal) const {
        const u64 next = (x << 2) & p.mask(), back = reverse >> 2;
        const unsigned inverse_bit = 1u << ((x >> p.shift()) ^ 3);
        unsigned result = 0;
        while (possible) {
            const unsigned b = std::countr_zero(possible);
            possible &= possible - 1;
            const u64 y = back | (u64(b ^ 3) << p.shift());
            const u64 z = next + b;
            if (z == reverse) continue;
            u64 packed = 0;
            if (find(std::min(z, y), &packed) == no_slot) continue;
            if (reciprocal && !((packed >> (z < y ? 60 : 56)) & inverse_bit)) continue;
            result |= 1u << b;
        }
        return result;
    }

    std::array<size_t, shard_count + 1> offsets_{};
    std::array<Shard, shard_count> shards_;
    double load_;
};

class Rescuer {
public:
    Rescuer(const Parameters& p, Table& nodes, Files& parts)
        : p_(p), nodes_(nodes), parts_(parts), data_(parts.size()) {}

    void read(const Read& read, bool rescue_gap = true) {
        const auto& s = read.sequence;
        const u64 mask = p_.mask();
        const int shift = p_.shift();
        u64 x = 0, y = 0, lx = 0, ly = 0;
        int valid = 0, left = -1;
        size_t left_slot = no_slot;
        u64 left_word = 0;
        const int max_gap = 3 * p_.k;
        std::array<u64, 128> keys;
        std::array<unsigned, 64> histogram{};
        shallow_.clear();
        unsigned observed = 0;
        for (int i = 0; i < int(s.size()); ++i) {
            const u64 b = base_code[uint8_t(s[i])];
            if (b > 3) {
                valid = 0;
                left = -1;
                continue;
            }
            x = ((x << 2) | b) & mask;
            y = (y >> 2) | ((b ^ 3) << shift);
            if (++valid < p_.k) continue;
            const u64 key = std::min(x, y);
            u64 value = 0;
            const size_t slot = nodes_.find(key, &value);
            if (slot == no_slot) {
                if (rescue_gap) {
                    const unsigned l = i >= p_.k ? base_code[uint8_t(s[i - p_.k])] : 4;
                    const unsigned r = i + 1 < int(s.size()) ? base_code[uint8_t(s[i + 1])] : 4;
                    keys[i & 127] = with_context(x, y, l, r);
                }
                ++histogram[0];
                continue;
            }
            const unsigned depth = packed_depth(value);
            ++histogram[depth];
            ++observed;
            if (depth <= shallow_count) shallow_.emplace_back(slot, depth);
            if (rescue_gap && left >= 0 && i - left > 1 && i - left <= max_gap &&
                (i - left <= p_.k || credible(read.quality, left + 1, i - p_.k + 1)) &&
                !nodes_.has_observed_extension(lx, ly, left_word, p_) &&
                !nodes_.has_observed_extension(y, x, value, p_)) {
                for (int j = left + 1; j < i; ++j) add(keys[j & 127]);
                nodes_.add_extension(left_slot, lx > ly, base_code[uint8_t(s[left + 1])]);
                nodes_.add_extension(slot, y > x, complement_context(base_code[uint8_t(s[i - p_.k])]));
            }
            left = i;
            lx = x;
            ly = y;
            left_slot = slot;
            left_word = value;
        }
        if (shallow_.empty()) return;
        unsigned median = 0;
        unsigned n = 0;
        while (median < 63 && (n += histogram[median]) * 2 < observed + histogram[0]) ++median;
        const unsigned cutoff = std::clamp((median + 5) / 6, 2u, shallow_count + 1);
        for (const auto& [slot, depth] : shallow_)
            if (depth >= cutoff) nodes_.support(slot);
    }

    void flush() {
        for (size_t i = 0; i < data_.size(); ++i) parts_.append(i, data_[i]);
    }

private:
    static bool credible(std::string_view q, int first, int end) {
        if (q.empty()) return false;
        unsigned risk = 0;
        for (int i = first; i < end; ++i) {
            const int phred = uint8_t(q[i]) - 33;
            if (phred < 23) return false;
            risk += 128 >> std::min(7, (phred - 23) / 3);
        }
        return risk <= 1600;
    }

    void add(u64 key) {
        const size_t bin = shard_of(shuffle(key & count_mask));
        auto& buffer = data_[bin];
        const size_t pos = buffer.size();
        buffer.resize(pos + sizeof(key));
        std::memcpy(buffer.data() + pos, &key, sizeof(key));
        if (buffer.size() >= (1 << 14)) parts_.append(bin, buffer);
    }

    Parameters p_;
    Table& nodes_;
    Files& parts_;
    std::vector<std::vector<uint8_t>> data_;
    std::vector<std::pair<size_t, unsigned>> shallow_;
};

size_t rescue(const Sample& sample, Table& graph, const Parameters& params, unsigned threads,
              const fs::path& scratch, const ReadCache* cache, bool restore, bool correct_pairs) {
    Files files(scratch, shard_count, "rescue.");
    std::vector<std::unique_ptr<Rescuer>> workers;
    for (unsigned i = 0; i < threads; ++i) workers.push_back(std::make_unique<Rescuer>(params, graph, files));
    auto consume = [&](unsigned t, ReadBatch& batch) {
        for (size_t i = 0; i < batch.size(); i += 2) {
            auto& first = batch[i];
            if (i + 1 == batch.size()) {
                workers[t]->read(first, restore);
                break;
            }
            auto& second = batch[i + 1];
            if (!cache && correct_pairs) correct_mates(first, second);
            if (restore && first.overlap) {
                const auto fused = merge_mates(first, second);
                if (fused.sequence.find('N') != std::string::npos) {
                    workers[t]->read(first, false);
                    workers[t]->read(second, false);
                }
                workers[t]->read(fused);
            } else {
                workers[t]->read(first, restore);
                workers[t]->read(second, restore);
            }
        }
    };
    if (cache) cache->distribute(threads, consume);
    else read_batches(sample, threads, true, consume, true, true);
    parallel(threads, workers.size(), [&](unsigned, size_t i) { workers[i]->flush(); });
    workers.clear();

    ShardSizes counts{};
    parallel(threads, shard_count, [&](unsigned, size_t i) {
        std::ifstream input(files.raw(i), std::ios::binary | std::ios::ate);
        if (!input) return;
        std::vector<u64> keys(size_t(input.tellg()) / sizeof(u64), 0);
        input.seekg(0);
        if (!input.read(reinterpret_cast<char*>(keys.data()), keys.size() * sizeof(u64)))
            throw std::runtime_error("cannot read rescued k-mers");
        input.close();
        fs::remove(files.raw(i));
        std::vector<u64> work;
        sort_words(keys, work, 2 * params.k);
        const auto rescued = collapse_depths(keys, 1);
        counts[i] = rescued.size();
        graph.rescue(i, rescued);
    });
    return std::accumulate(counts.begin(), counts.end(), size_t(0));
}

struct Cursor {
    size_t slot;
    u64 x, y;

    Cursor step(unsigned b, const Parameters& p, const Table& nodes) const {
        const u64 a = ((x << 2) | b) & p.mask();
        const u64 rev = (y >> 2) | (u64(b ^ 3) << p.shift());
        return {nodes.find(std::min(a, rev)), a, rev};
    }
    Cursor reverse() const { return {slot, y, x}; }
    bool reversed() const { return x > y; }
};

using End = int32_t;

struct Unit {
    std::string seq;
    float depth;
    uint8_t masks[2];
    bool live = true;
    std::array<End, 4> exits[2]{};
};

class UnitSink {
public:
    UnitSink(unsigned threads, const fs::path& scratch, bool spill)
        : paths_(spill ? threads : 0), outputs_(paths_.size()), counts_(threads), groups_(spill ? 0 : threads) {
        for (unsigned t = 0; t < paths_.size(); ++t) paths_[t] = scratch / ("unitigs." + std::to_string(t));
    }

    ~UnitSink() {
        for (auto* file : outputs_) if (file) std::fclose(file);
        for (const auto& name : paths_) {
            std::error_code error;
            fs::remove(name, error);
        }
    }

    void put(unsigned t, Unit&& unit) {
        ++counts_[t];
        if (paths_.empty()) {
            groups_[t].push_back(std::move(unit));
            return;
        }
        auto& file = outputs_[t];
        if (!file) {
            file = std::fopen(paths_[t].c_str(), "wb");
            if (!file) throw std::runtime_error("cannot create compacted graph partition");
        }
        const Record data{unit.seq.size(), unit.depth, {unit.masks[0], unit.masks[1]}};
        if (std::fwrite(&data, sizeof(data), 1, file) != 1 ||
            std::fwrite(unit.seq.data(), 1, unit.seq.size(), file) != unit.seq.size())
            throw std::runtime_error("cannot write compacted graph");
    }

    std::vector<Unit> materialize(unsigned threads) {
        std::vector<size_t> first(counts_.size() + 1);
        std::partial_sum(counts_.begin(), counts_.end(), first.begin() + 1);
        if (paths_.empty()) {
            std::vector<Unit> result;
            result.reserve(first.back());
            for (auto& group : groups_) {
                std::move(group.begin(), group.end(), std::back_inserter(result));
                std::vector<Unit>().swap(group);
            }
            return result;
        }
        for (auto& file : outputs_) {
            if (!file) continue;
            const int status = std::fclose(file);
            file = nullptr;
            if (status) throw std::runtime_error("cannot finish compacted graph");
        }
        std::vector<Unit> result(first.back());
        parallel(threads, paths_.size(), [&](unsigned, size_t t) {
            if (first[t] == first[t + 1]) return;
            std::ifstream file(paths_[t], std::ios::binary);
            for (size_t i = first[t]; i < first[t + 1]; ++i) {
                Record r;
                if (!file.read(reinterpret_cast<char*>(&r), sizeof(r))) throw std::runtime_error("missing compacted graph record");
                auto& unit = result[i];
                unit.seq.resize(r.length);
                unit.depth = r.depth;
                std::copy(std::begin(r.masks), std::end(r.masks), unit.masks);
                if (!file.read(unit.seq.data(), unit.seq.size())) throw std::runtime_error("missing compacted graph sequence");
            }
            file.close();
            fs::remove(paths_[t]);
        });
        return result;
    }

private:
    struct Record {
        size_t length;
        float depth;
        uint8_t masks[2];
    };
    std::vector<fs::path> paths_;
    std::vector<std::FILE*> outputs_;
    std::vector<size_t> counts_;
    std::vector<std::vector<Unit>> groups_;
};

inline size_t id(End end) { return size_t(std::abs(end) - 1); }

bool one(unsigned bits) { return bits && !(bits & (bits - 1)); }

class Compactor {
public:
    Compactor(const Table& nodes, const Parameters& p)
        : nodes_(nodes), p_(p), marked_(std::make_unique<u64[]>((nodes.size() + 63) / 64)) {}

    void extract(unsigned threads, UnitSink& sink) {
        const auto blocks = nodes_.blocks(16384);
        parallel(threads, blocks.size(), [&](unsigned thread, size_t chunk) {
            std::vector<size_t> positions;
            const auto [begin, count] = blocks[chunk];
            for (size_t i = begin; i < begin + count; ++i) {
                const u64 value = nodes_.word(i);
                if (!(value & depth_mask) || seen(i)) continue;
                const u64 key = nodes_.key(i, value);
                Cursor cur{i, key, revcomp(key, p_.k)};
                for (int orientation = 0; orientation < 2; ++orientation, cur = cur.reverse()) {
                    if (!boundary(cur)) continue;
                    auto unit = follow(cur, positions, false);
                    if (!unit.seq.empty()) sink.put(thread, std::move(unit));
                }
            }
        });
        std::vector<size_t> positions;
        for (const auto [begin, count] : blocks) {
            for (size_t i = begin; i < begin + count; ++i) {
                const u64 value = nodes_.word(i);
                if (!(value & depth_mask) || seen(i)) continue;
                const u64 key = nodes_.key(i, value);
                auto unit = follow({i, key, revcomp(key, p_.k)}, positions, true);
                if (!unit.seq.empty()) sink.put(0, std::move(unit));
            }
        }

    }

private:
    bool seen(size_t i) const {
        i = nodes_.flat(i);
        const std::atomic_ref<u64> word(marked_[i / 64]);
        return word.load(std::memory_order_relaxed) & (u64(1) << (i & 63));
    }

    bool mark(size_t i) {
        i = nodes_.flat(i);
        std::atomic_ref<u64> word(marked_[i / 64]);
        const u64 bit = u64(1) << (i & 63);
        return (word.fetch_or(bit, std::memory_order_relaxed) & bit) == 0;
    }

    bool boundary(const Cursor& cur) const {
        const unsigned left = nodes_.links(cur.slot, !cur.reversed());
        if (!one(left)) return true;
        const Cursor back = cur.reverse().step(std::countr_zero(left), p_, nodes_);
        return !one(nodes_.links(back.slot, !back.reversed()));
    }

    Unit follow(Cursor start, std::vector<size_t>& positions, bool residual) {
        if (seen(start.slot)) return {};
        positions.clear();
        positions.push_back(start.slot);
        const unsigned left = nodes_.links(start.slot, !start.reversed());
        std::string seq = decode(start.x, p_.k);
        double depth = nodes_.depth(start.slot);
        Cursor cur = start;
        unsigned right = 0;
        Cursor checkpoint = start;
        size_t period = 1, walked = 0;
        while (true) {
            right = nodes_.links(cur.slot, cur.reversed());
            if (!one(right)) break;
            const unsigned b = std::countr_zero(right);
            const Cursor next = cur.step(b, p_, nodes_);
            if (!one(nodes_.links(next.slot, !next.reversed()))) break;
            if (next.slot == start.slot || (residual && seen(next.slot))) break;
            if (next.slot == checkpoint.slot && next.x == checkpoint.x) break;
            cur = next;
            depth += nodes_.depth(cur.slot);
            positions.push_back(cur.slot);
            seq += bases[b];
            if (++walked == period) {
                checkpoint = cur;
                period *= 2;
                walked = 0;
            }
        }

        if (!residual && (cur.slot < start.slot ||
                          (cur.slot == start.slot && start.reversed() && boundary(start.reverse())))) return {};
        if (!mark(start.slot)) return {};
        for (size_t j = 1; j < positions.size(); ++j) mark(positions[j]);
        if (!(left | right) && seq.size() < 2 * size_t(p_.k)) return {};
        return {std::move(seq), float(depth / positions.size()), {uint8_t(right), uint8_t(left)}};
    }

    const Table& nodes_;
    Parameters p_;
    std::unique_ptr<u64[]> marked_;
};

class UnitGraph {
public:
    UnitGraph(std::vector<Unit> units, const Parameters& p, unsigned threads)
        : units_(std::move(units)), k_(p.k) {
        struct Entrance { u64 key; End end; };
        std::vector<Entrance> ends(units_.size() * 2);
        if (units_.size() >= size_t(std::numeric_limits<End>::max() - 1))
            throw std::runtime_error("too many graph segments");
        for (size_t i = 0; i < units_.size(); ++i) {
            const auto& seq = units_[i].seq;
            ends[2 * i] = {encode(std::string_view(seq).substr(0, k_)), End(i + 1)};
            ends[2 * i + 1] = {revcomp(encode(std::string_view(seq).substr(seq.size() - k_)), k_), -End(i + 1)};
        }
        std::sort(ends.begin(), ends.end(), [](auto a, auto b) { return a.key < b.key; });
        constexpr size_t block = 4096;
        parallel(threads, (units_.size() + block - 1) / block, [&](unsigned, size_t j) {
            const size_t end = std::min(units_.size(), (j + 1) * block);
            for (size_t i = j * block; i < end; ++i) {
                auto& u = units_[i];
                const auto seq = std::string_view(u.seq);
                const auto mask = p.mask();
                const u64 tails[] = {encode(seq.substr(seq.size() - k_)),
                                     revcomp(encode(seq.substr(0, k_)), k_)};
                for (int orient = 0; orient < 2; ++orient) {
                    const u64 next = (tails[orient] << 2) & mask;
                    for (unsigned bits = u.masks[orient]; bits; bits &= bits - 1) {
                        const unsigned b = std::countr_zero(bits);
                        const u64 key = next | b;
                        const auto found = std::lower_bound(ends.begin(), ends.end(), key,
                                                           [](Entrance e, u64 w) { return e.key < w; });
                        if (found != ends.end() && found->key == key) u.exits[orient][b] = found->end;
                    }
                }
            }
        });
    }

    void clean() {
        for (unsigned round = 0; round < 9; ++round) {
            size_t killed = 0;
            for (End i = 1; i <= End(units_.size()); ++i) {
                if (!unit(i).live || unit(i).seq.size() > size_t(3 * k_ + 16)) continue;
                killed += peel_tip(i);
                if (unit(i).live) killed += peel_tip(-i);
            }
            for (End i = 1; i <= End(units_.size()); ++i) {
                if (!unit(i).live) continue;
                killed += bubble(i);
                killed += bubble(-i);
            }
            if (!killed) break;
        }
    }

    std::vector<ShortSegment> contigs() const {
        std::vector<uint8_t> used(units_.size());
        std::vector<ShortSegment> result;
        std::vector<std::pair<End, End>> endpoints;
        std::vector<u32> entrance(2 * units_.size(), no_segment);
        auto index = [](End e) { return 2 * id(e) + (e < 0); };
        auto follow = [&](End start) {
            std::string seq = oriented(start);
            used[id(start)] = 1;
            End edge = start;
            double depth = unit(start).depth * seq.size();
            size_t depth_length = seq.size();
            while (true) {
                const End next = single(edge);
                if (!next || used[id(next)] || single(-next) != -edge) break;
                if (next > 0) {
                    seq.append(unit(next).seq, k_ - 1, std::string::npos);
                } else {
                    const auto& s = unit(next).seq;
                    for (size_t j = s.size() - (k_ - 1); j > 0; --j)
                        seq += bases[base_code[uint8_t(s[j - 1])] ^ 3];
                }
                used[id(next)] = 1;
                const size_t n = unit(next).seq.size() - (k_ - 1);
                depth += unit(next).depth * n;
                depth_length += n;
                edge = next;
            }
            if (single(edge) == start && single(-start) == -edge && seq.size() >= size_t(k_))
                seq.resize(seq.size() - (k_ - 1));
            if (result.size() >= no_segment / 2) throw std::runtime_error("too many compacted contigs");
            entrance[index(start)] = u32(result.size() * 2);
            entrance[index(-edge)] = u32(result.size() * 2 + 1);
            endpoints.emplace_back(edge, -start);
            result.push_back({std::move(seq), float(depth / depth_length)});
        };
        for (End i = 1; i <= End(units_.size()); ++i) {
            if (!unit(i).live || used[id(i)]) continue;
            for (End e : {i, -i}) {
                const End before = single(-e);
                if (!before || single(-before) != e) {
                    follow(e);
                    break;
                }
            }
        }
        for (End i = 1; i <= End(units_.size()); ++i)
            if (unit(i).live && !used[id(i)]) follow(i);
        for (size_t i = 0; i < endpoints.size(); ++i) {
            const End ends[] = {endpoints[i].first, endpoints[i].second};
            for (unsigned orient = 0; orient < 2; ++orient) {
                auto& exits = result[i].exits[orient];
                const auto& adj = next(ends[orient]);
                for (unsigned b = 0; b < 4; ++b)
                    if (adj[b] && unit(adj[b]).live) exits[b] = entrance[index(adj[b])];
            }
        }
        return result;
    }

private:
    const Unit& unit(End e) const { return units_[id(e)]; }
    const std::array<End, 4>& next(End e) const { return unit(e).exits[e < 0]; }

    std::string oriented(End e) const { return e > 0 ? unit(e).seq : reverse_sequence(unit(e).seq); }

    End single(End e) const {
        End only = 0;
        for (End n : next(e)) {
            if (n && unit(n).live) {
                if (only) return 0;
                only = n;
            }
        }
        return only;
    }

    struct Arm {
        std::array<End, 32> walk{};
        unsigned size = 0;
        End merge = 0;
        size_t extent = 0;
        double weighted_depth = 0;

        float depth() const { return extent ? weighted_depth / extent : 0; }
    };

    Arm trace(End first, size_t limit) const {
        Arm arm;
        End cur = first;
        while (arm.size < arm.walk.size()) {
            const auto& u = unit(cur);
            const size_t length = u.seq.size() - (k_ - 1);
            if (arm.extent + length > limit) return {};
            for (unsigned i = 0; i < arm.size; ++i) if (id(arm.walk[i]) == id(cur)) return {};
            arm.walk[arm.size++] = cur;
            arm.extent += length;
            arm.weighted_depth += u.depth * double(length);
            const End to = single(cur);
            if (!to || id(cur) == id(to)) return {};
            if (single(-to) != -cur) {
                arm.merge = to;
                return arm;
            }
            cur = to;
        }
        return {};
    }

    size_t kill(const Arm& arm) {
        for (unsigned i = 0; i < arm.size; ++i) units_[id(arm.walk[i])].live = false;
        return arm.size;
    }

    size_t peel_tip(End e) {
        for (End prev : next(-e)) if (prev && unit(prev).live) return 0;
        const Arm arm = trace(e, 3 * k_ + 18);
        if (!arm.merge || id(arm.merge) == id(e)) return 0;
        const End last = arm.walk[arm.size - 1];
        float alternative = 0;
        for (End other : next(-arm.merge)) {
            if (!other || id(other) == id(last) || !unit(other).live) continue;
            alternative = std::max(alternative, unit(other).depth);
            if (const End upstream = single(other); upstream && id(upstream) != id(last))
                alternative = std::max(alternative, 0.55f * unit(upstream).depth + 0.45f * unit(other).depth);
        }
        const float depth = arm.depth();
        if ((arm.extent <= size_t(k_ + 2) && depth < alternative * 0.82f && alternative >= 1.65f) ||
            (depth <= 3.2f && depth < alternative * 0.49f && alternative >= 2.5f) ||
            (arm.extent <= size_t(k_) && depth < 1.71f && alternative >= 1.75f))
            return kill(arm);
        return 0;
    }

    std::string spell(const Arm& arm) const {
        std::string text;
        text.reserve(arm.extent + k_ - 1);
        for (unsigned i = 0; i < arm.size; ++i) {
            auto piece = oriented(arm.walk[i]);
            text.append(piece, i ? k_ - 1 : 0, std::string::npos);
        }
        return text;
    }

    static bool close_sequence(std::string_view a, std::string_view b, int limit) {
        while (!a.empty() && !b.empty() && a.front() == b.front()) {
            a.remove_prefix(1);
            b.remove_prefix(1);
        }
        while (!a.empty() && !b.empty() && a.back() == b.back()) {
            a.remove_suffix(1);
            b.remove_suffix(1);
        }
        if (a.empty() || b.empty()) return std::max(a.size(), b.size()) <= size_t(limit);
        if (std::abs(int(a.size()) - int(b.size())) > limit || a.size() > 192 || b.size() > 192) return false;
        int mismatch = 0;
        if (a.size() == b.size()) {
            for (size_t i = 0; i < a.size(); ++i) mismatch += a[i] != b[i];
            if (mismatch <= limit) return true;
        }
        std::array<int, 194> previous{}, row{};
        for (size_t j = 0; j <= b.size(); ++j) previous[j] = j;
        for (int i = 1; i <= int(a.size()); ++i) {
            const int lo = std::max(1, i - limit), hi = std::min(int(b.size()), i + limit);
            row[lo - 1] = lo == 1 ? i : limit + 1;
            int best = limit + 1;
            for (int j = lo; j <= hi; ++j) {
                row[j] = std::min({previous[j] + 1, row[j - 1] + 1,
                                   previous[j - 1] + (a[i - 1] != b[j - 1])});
                best = std::min(best, row[j]);
            }
            if (best > limit) return false;
            if (hi < int(b.size())) row[hi + 1] = limit + 1;
            previous.swap(row);
        }
        return previous[b.size()] <= limit;
    }

    size_t bubble(End start) {
        std::array<Arm, 4> arms;
        unsigned count = 0;
        size_t alternatives = 0;
        for (End end : next(start)) alternatives += end && unit(end).live;
        if (alternatives < 2) return 0;
        for (End end : next(start)) {
            if (!end || !unit(end).live || id(end) == id(start) || single(-end) != -start) continue;
            Arm arm = trace(end, 4 * k_ + 18);
            if (arm.merge && id(arm.merge) != id(start)) arms[count++] = std::move(arm);
        }
        for (unsigned i = 0; i < count; ++i) {
            const auto& a = arms[i];
            for (unsigned j = i + 1; j < count; ++j) {
                const auto& b = arms[j];
                if (a.merge != b.merge) continue;
                const float da = a.depth(), db = b.depth();
                const float ratio = std::min(da, db) / std::max(da, db);
                const auto s = spell(a), t = spell(b);
                const int cutoff = ratio < 0.57f ? 6 : 3;
                if (!close_sequence(s, t, cutoff)) continue;
                if (da > db || (da == db && s < t)) return kill(b);
                return kill(a);
            }
        }
        return 0;
    }

    std::vector<Unit> units_;
    int k_;
};

size_t graph_budget() {
    constexpr u64 gib = u64(1) << 30;
    u64 limit = 64 * gib;
    for (const auto* path : {"/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"}) {
        std::ifstream input(path);
        u64 value = 0;
        if (input >> value && value >= 2 * gib) limit = std::min(limit, value);
    }
    return size_t(limit * 0.85);
}

template <class Fn>
void read_evidence(const fs::path& path, Fn fn) {
    std::ifstream input(path, std::ios::binary);
    if (!input) return;
    std::array<Evidence, 8192> buffer;
    do {
        input.read(reinterpret_cast<char*>(buffer.data()), sizeof(buffer));
        const size_t n = input.gcount() / sizeof(Evidence);
        for (size_t j = 0; j < n; ++j) fn(buffer[j]);
    } while (input);
    if (input.bad()) throw std::runtime_error("cannot read counted k-mers");
}

unsigned effective_cutoff(const Files& files, unsigned threads, ShardSizes& sizes, size_t allowed) {
    if (std::accumulate(sizes.begin(), sizes.end(), size_t(0)) <= allowed) return 2;
    using Histogram = std::array<ShardSizes, 64>;
    std::vector<Histogram> counts(threads);
    parallel(threads, files.size(), [&](unsigned t, size_t i) {
        read_evidence(files.solids(i), [&](Evidence e) {
            counts[t][e.word >> 58][shard_of(shuffle(e.word & count_mask))] += 1;
        });
    });

    Histogram sum{};
    for (const auto& hist : counts)
        for (unsigned i = 2; i < sum.size(); ++i)
            for (size_t s = 0; s < shard_count; ++s) sum[i][s] += hist[i][s];
    size_t retained = std::accumulate(sizes.begin(), sizes.end(), size_t(0));
    unsigned cutoff = 2;
    while (retained > allowed && cutoff < 63) {
        for (size_t s = 0; s < shard_count; ++s) {
            sizes[s] -= sum[cutoff][s];
            retained -= sum[cutoff][s];
        }
        ++cutoff;
    }
    if (retained > allowed) throw std::runtime_error("solid graph exceeds the available memory budget");
    return cutoff;
}


}  // namespace

void short_assembly(const Sample& sample, Fasta& output, unsigned threads, const fs::path& scratch) {
    Parameters params;
    u64 compressed = 0;
    for (const auto& file : sample.files) {
        std::error_code error;
        compressed += fs::file_size(file, error) * !error;
    }
    const size_t partitions = compressed < 300000000 ? 128 : compressed < 5000000000ULL ? 512
                            : compressed < 15000000000ULL ? 2048 : 4096;
    Files files(scratch, partitions);
    std::error_code space_error;
    const auto space = fs::space(scratch, space_error);
    const bool store_reads = !space_error && space.available > compressed * 5 + (u64(1) << 30);
    auto cache = store_reads ? std::make_unique<ReadCache>(scratch, threads) : nullptr;
    const bool correct_pairs = overlapping_library(sample);
    if (correct_pairs) std::cerr << "correcting confidently overlapping mates\n";
    std::vector<std::unique_ptr<Partitioner>> partitioners;
    for (unsigned i = 0; i < threads; ++i) partitioners.push_back(std::make_unique<Partitioner>(params, files));
    const auto stats = read_batches(sample, threads, true, [&](unsigned t, ReadBatch& batch) {
        if (correct_pairs) {
            for (size_t i = 0; i + 1 < batch.size(); i += 2) correct_mates(batch[i], batch[i + 1]);
        }
        for (const auto& read : batch) partitioners[t]->read(read.sequence);
        if (cache) cache->append(t, batch);
    }, bool(cache) || correct_pairs, true);
    if (cache) cache->close();
    parallel(threads, partitioners.size(), [&](unsigned, size_t i) { partitioners[i]->flush(); });
    partitioners.clear();
    std::cerr << stats.reads << " reads, " << stats.bases << " input bases\n";

    std::vector<ShardSizes> sizes(threads);
    parallel(threads, partitions, [&](unsigned t, size_t i) { count_partition(files, i, params, sizes[t]); });
    ShardSizes counts{};
    for (const auto& group : sizes)
        for (size_t i = 0; i < shard_count; ++i) counts[i] += group[i];
    const size_t budget = graph_budget();
    const unsigned cutoff = effective_cutoff(files, threads, counts, size_t(budget * 0.82 / sizeof(u64)));
    const size_t solid = std::accumulate(counts.begin(), counts.end(), size_t(0));
    std::cerr << solid << " solid " << params.k << "-mers at count >= " << cutoff << '\n';

    UnitSink sink(threads, scratch, solid > 1200000000ULL);
    if (solid) {
        Table graph(counts);
        parallel(threads, partitions, [&](unsigned, size_t i) {
            read_evidence(files.solids(i), [&](Evidence value) {
                if ((value.word >> 58) >= cutoff) graph.insert(value);
            });
            fs::remove(files.solids(i));
        });
        const bool restore = solid <= size_t(budget * 0.78 / sizeof(u64));
        const auto rescue_count = rescue(sample, graph, params, threads, scratch, cache.get(), restore, correct_pairs);
        std::cerr << rescue_count << " read-supported singleton k-mers restored\n";
        const size_t discarded = graph.finish_support(true, threads);
        if (discarded) std::cerr << discarded << " k-mers below their read-local coverage support\n";
        const auto blocks = graph.blocks(32768);
        parallel(threads, blocks.size(), [&](unsigned, size_t i) {
            const auto [begin, count] = blocks[i];
            for (size_t j = begin; j < begin + count; ++j) graph.link(j, params);
        });
        parallel(threads, blocks.size(), [&](unsigned, size_t i) {
            const auto [begin, count] = blocks[i];
            for (size_t j = begin; j < begin + count; ++j) graph.reconnect(j, params);
        });
        Compactor compact(graph, params);
        compact.extract(threads, sink);
    }

    auto units = sink.materialize(threads);
    std::cerr << units.size() << " compact graph segments\n";
    std::vector<ShortSegment> segments;
    {
        UnitGraph graph(std::move(units), params, threads);
        graph.clean();
        segments = graph.contigs();
    }
    if (segments.empty()) return;
    auto contigs = link_short_segments(std::move(segments), sample, threads,
                                       stats.bases / std::max<u64>(1, stats.reads), params.k, cache.get());
    const auto before = output.count();
    for (const auto& seq : contigs) {
        if (seq.size() >= 500) output.write(sample.name, seq);
    }
    if (output.count() == before && !contigs.empty()) {
        const auto longest = std::max_element(contigs.begin(), contigs.end(),
                                              [](const auto& a, const auto& b) { return a.size() < b.size(); });
        output.write(sample.name, *longest);
    }
}

}  // namespace es
