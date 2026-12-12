#include "short_reads.hpp"

namespace es {

int paired_overlap(std::string_view forward, std::string_view reverse_mate) {
    constexpr int minimum = 19, seed = 11;
    const int max_overlap = std::min(forward.size(), reverse_mate.size());
    if (max_overlap < minimum) return 0;
    int best = 0, best_score = 0, alternative = 0;
    std::array<int, 80> offsets{};
    unsigned count = 0;
    for (int s : {0, 8, 16, 25}) {
        if (s + seed > int(reverse_mate.size())) continue;
        const auto needle = reverse_mate.substr(s, seed);
        size_t from = int(forward.size()) - max_overlap + s;
        while (from < forward.size()) {
            const size_t start = forward.find(needle, from);
            if (start == std::string_view::npos || int(start) - s > int(forward.size()) - minimum) break;
            from = start + 1;
            const int overlap = forward.size() - (start - s);
            if (overlap < s + seed || overlap > max_overlap) continue;
            if (std::find(offsets.begin(), offsets.begin() + count, overlap) != offsets.begin() + count) continue;
            if (count == offsets.size()) return 0;
            offsets[count++] = overlap;

            int mismatch = 0;
            for (int i = 0; i < overlap; ++i) {
                mismatch += base_code[uint8_t(forward[forward.size() - overlap + i])] !=
                            base_code[uint8_t(reverse_mate[i])];
                if (mismatch > 1 + overlap / 20) break;
            }
            const int score = overlap - 7 * mismatch;
            if (mismatch > 1 + overlap / 20 || score < 18) continue;
            if (score > best_score) {
                alternative = best_score;
                best_score = score;
                best = overlap;
            } else {
                alternative = std::max(alternative, score);
            }
        }
    }
    return best_score >= alternative + 7 ? best : 0;
}

bool overlapping_library(const Sample& sample) {
    if (sample.files.size() < 2) return false;
    Fastq f1(sample.files[0]), f2(sample.files[1]);
    std::string s1, s2;
    unsigned overlap = 0, n = 0;
    while (n < 768 && f1.read(s1) && f2.read(s2)) {
        ++n;
        overlap += paired_overlap(s1, reverse_sequence(s2)) >= 27;
    }
    return n >= 12 && overlap * 5 >= n;
}

void correct_mates(Read& a, Read& b) {
    const int overlap = paired_overlap(a.sequence, reverse_sequence(b.sequence));
    if (!overlap) return;
    a.overlap = overlap;
    for (int i = 0; i < overlap; ++i) {
        const size_t x = a.sequence.size() - overlap + i;
        const size_t y = b.sequence.size() - i - 1;
        const unsigned left = base_code[uint8_t(a.sequence[x])], right = base_code[uint8_t(b.sequence[y])];
        if (left == (right ^ 3)) continue;
        const int qa = a.quality[x], qb = b.quality[y];
        if (left < 4 && qa >= 58 && (right >= 4 || qa >= qb + 6)) {
            b.sequence[y] = bases[left ^ 3];
        } else if (right < 4 && qb >= 58 && (left >= 4 || qb >= qa + 6)) {
            a.sequence[x] = bases[right ^ 3];
        }
    }
}

Read merge_mates(const Read& a, const Read& b) {
    const size_t span = a.overlap;
    if (!span) return {};
    const size_t start = a.sequence.size() - span;
    Read result;
    result.sequence = a.sequence;
    result.quality = a.quality;
    const size_t n = start + b.sequence.size();
    result.sequence.resize(n);
    result.quality.resize(n);
    for (size_t i = 0; i < b.sequence.size(); ++i) {
        const size_t j = b.sequence.size() - i - 1;
        const unsigned code = base_code[uint8_t(b.sequence[j])];
        const char base = code < 4 ? bases[code ^ 3] : 'N';
        if (i >= span || int(b.quality[j]) >= int(a.quality[start + i]) + 4) {
            result.sequence[start + i] = base;
            result.quality[start + i] = b.quality[j];
        }
        if (i >= span) continue;
        const char given = a.sequence[start + i];
        if (base_code[uint8_t(given)] == base_code[uint8_t(base)]) {
            result.quality[start + i] = char(std::min(80, std::max(a.quality[start + i], b.quality[j]) + 5));
        } else if (std::abs(int(b.quality[j]) - int(a.quality[start + i])) < 4) {
            result.sequence[start + i] = 'N';
        }
    }
    return result;
}

ReadCache::ReadCache(const fs::path& scratch, unsigned threads)
    : paths_(threads), streams_(threads), buffers_(threads) {
    for (unsigned t = 0; t < threads; ++t) paths_[t] = scratch / ("reads." + std::to_string(t));
}

ReadCache::~ReadCache() {
    for (auto out : streams_) if (out) std::fclose(out);
    for (const auto& path : paths_) {
        std::error_code ignored;
        fs::remove(path, ignored);
    }
}

void ReadCache::append(unsigned t, const ReadBatch& reads) {
    auto& out = streams_[t];
    auto& buffer = buffers_[t];
    buffer.clear();
    for (const auto& read : reads) {
        const u32 n = read.sequence.size();
        const u32 header[] = {n, read.overlap};
        const size_t p = buffer.size();
        buffer.resize(p + sizeof(header) + n);
        std::memcpy(buffer.data() + p, header, sizeof(header));
        uint8_t* dest = buffer.data() + p + sizeof(header);
        for (u32 j = 0; j < n; ++j) {
            const auto code = base_code[uint8_t(read.sequence[j])];
            const auto phred = std::clamp(int(uint8_t(read.quality[j])) - 33, 0, 62);
            dest[j] = code < 4 ? ((phred << 2) | code) : 255;
        }
    }
    if (!out) {
        out = std::fopen(paths_[t].c_str(), "wb");
        if (!out) throw std::runtime_error("cannot create packed short reads");
    }
    if (std::fwrite(buffer.data(), 1, buffer.size(), out) != buffer.size())
        throw std::runtime_error("cannot write packed short reads");
}

void ReadCache::close() {
    for (auto& out : streams_) {
        if (!out) continue;
        const int status = std::fclose(out);
        out = nullptr;
        if (status) throw std::runtime_error("cannot finish packed short reads");
    }
    buffers_.clear();
}

void ReadCache::distribute(unsigned threads, const BatchConsumer& consume) const {
    parallel(threads, paths_.size(), [&](unsigned t, size_t i) {
        std::unique_ptr<std::FILE, decltype(&std::fclose)> file(std::fopen(paths_[i].c_str(), "rb"), &std::fclose);
        if (!file) return;
        auto* raw = file.get();
        ReadBatch batch;
        std::vector<uint8_t> buffer;
        size_t size = 0;
        while (true) {
            u32 header[2];
            const size_t read = fread_unlocked(header, 1, sizeof(header), raw);
            if (!read && !std::ferror(raw)) break;
            if (read != sizeof(header)) throw std::runtime_error("cannot read packed short-read header");
            const size_t n = header[0];
            buffer.resize(n);
            if (fread_unlocked(buffer.data(), 1, n, raw) != n)
                throw std::runtime_error("cannot read packed short-read sequence");
            batch.emplace_back();
            auto& read_seq = batch.back();
            read_seq.sequence.resize(n);
            read_seq.quality.resize(n);
            read_seq.overlap = header[1];
            for (size_t j = 0; j < n; ++j) {
                const unsigned char value = buffer[j];
                read_seq.sequence[j] = value == 255 ? 'N' : bases[value & 3];
                read_seq.quality[j] = value == 255 ? '!' : char(33 + (value >> 2));
            }
            size += 2 * n + 64;
            if (size >= 1 << 20 && !(batch.size() & 1)) {
                consume(t, batch);
                batch.clear();
                size = 0;
            }
        }
        if (!batch.empty()) consume(t, batch);
    });
}

}  // namespace es
