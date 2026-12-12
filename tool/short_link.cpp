#include "short_link.hpp"

#include <cmath>
#include <iostream>
#include <tuple>

namespace es {
namespace {

constexpr unsigned seed_k = 23;
constexpr unsigned anchor_min = 73;
constexpr unsigned seed_bins = 128;
constexpr unsigned vote_bins = 128;
constexpr u64 seed_mask = (u64(1) << (2 * seed_k)) - 1;

template <class Emit>
void seeds(std::string_view seq, unsigned offset, Emit emit) {
    u64 f = 0, r = 0;
    unsigned span = 0;
    for (unsigned i = 0; i < seq.size(); ++i) {
        const unsigned b = base_code[uint8_t(seq[i])];
        if (b >= 4) {
            span = 0;
            continue;
        }
        f = ((f << 2) | b) & seed_mask;
        r = (r >> 2) | (u64(b ^ 3) << (2 * (seed_k - 1)));
        if (++span < seed_k) continue;
        const u64 hash = mix(std::min(f, r) + 78);
        if (!(hash & 3) && f && r) emit(hash >> 2, i + offset + 1 - seed_k, f > r);
    }
}

struct EndSeed {
    u32 key, id, place;
};

class ShortIndex {
public:
    ShortIndex(const std::vector<ShortSegment>& segments, unsigned threads, unsigned width, unsigned minimum = anchor_min)
        : index_(seed_bins), prefix_(seed_bins) {
        using Buffers = std::vector<std::vector<EndSeed>>;
        std::vector<Buffers> local(threads, Buffers(seed_bins));
        constexpr size_t block = 512;
        parallel(threads, (segments.size() + block - 1) / block, [&](unsigned t, size_t i) {
            for (size_t j = i * block; j < std::min((i + 1) * block, segments.size()); ++j) {
                const auto s = std::string_view(segments[j].sequence);
                if (s.size() < minimum) continue;
                auto emit = [&](u64 h, u32 q, bool rev) {
                    local[t][h & (seed_bins - 1)].push_back({u32(h >> 7), u32(j), (q << 1) | rev});
                };
                if (s.size() <= 2 * width) {
                    seeds(s, 0, emit);
                } else {
                    seeds(s.substr(0, width), 0, emit);
                    seeds(s.substr(s.size() - width), s.size() - width, emit);
                }
            }
        });
        size_t entries = 0;
        for (const auto& group : local) for (const auto& bin : group) entries += bin.size();
        bits_ = std::clamp<int>(std::bit_width(std::max<size_t>(64, entries / (12 * seed_bins))), 6, 15);
        parallel(threads, index_.size(), [&](unsigned, size_t i) {
            auto& out = index_[i];
            size_t n = 0;
            for (const auto& group : local) n += group[i].size();
            out.reserve(n);
            for (auto& group : local) {
                out.insert(out.end(), group[i].begin(), group[i].end());
                std::vector<EndSeed>().swap(group[i]);
            }
            std::sort(out.begin(), out.end(), [](auto a, auto b) { return a.key < b.key; });
            prefix_[i].resize((1 << bits_) + 1);
            unsigned p = 0;
            for (u32 j = 0; j < out.size(); ++j) {
                const unsigned block = out[j].key >> (32 - bits_);
                while (p <= block) prefix_[i][p++] = j;
            }
            while (p < prefix_[i].size()) prefix_[i][p++] = out.size();
        });
    }

    template <class Fn> void visit(u64 h, Fn fn) const {
        constexpr int max_frequency = 10;
        const size_t bucket = h & (seed_bins - 1);
        const auto& v = index_[bucket];
        const u32 key = u32(h >> 7), block = key >> (32 - bits_);
        const auto end = v.begin() + prefix_[bucket][block + 1];
        auto it = std::lower_bound(v.begin() + prefix_[bucket][block], end, key,
                                   [](auto a, u32 b) { return a.key < b; });
        if (end - it > max_frequency && (it + max_frequency)->key == key) return;
        for (; it != end && it->key == key; ++it) fn(*it);
    }

private:
    std::vector<std::vector<EndSeed>> index_;
    std::vector<std::vector<u32>> prefix_;
    int bits_;
};

struct Placement {
    u32 handle;
    int begin, end;
    int score = 0, mismatch = 0;
};

const ShortSegment& segment(const std::vector<ShortSegment>& segments, u32 handle) {
    return segments[handle >> 1];
}

char base(const ShortSegment& s, u32 handle, size_t i) {
    if (handle & 1) return bases[base_code[uint8_t(s.sequence[s.sequence.size() - 1 - i])] ^ 3];
    return s.sequence[i];
}

void placements(const Read& r, const ShortIndex& index, const std::vector<ShortSegment>& seg,
                std::vector<Placement>& result) {
    result.clear();
    const auto& seq = r.sequence;
    seeds(seq, 0, [&](u64 h, u32 place, bool reverse) {
        index.visit(h, [&](EndSeed hit) {
            const int length = seg[hit.id].sequence.size();
            const bool rev = bool(hit.place & 1) != reverse;
            const int p = rev ? length - int(hit.place >> 1) - int(seed_k) : int(hit.place >> 1);
            const u32 handle = (hit.id << 1) | rev;
            const int start = int(place) - p;
            const int stop = start + length;
            if (std::abs(start) > 1550 && std::abs(stop) > 1550) return;
            for (const auto& a : result) if (a.handle == handle && a.begin == start) return;
            if (result.size() < 60) result.push_back({handle, start, stop});
        });
    });
    size_t found = 0;
    int best = 0;
    for (auto a : result) {
        const int from = std::max(0, a.begin), to = std::min<int>(seq.size(), a.end);
        const int n = to - from;
        if (n < 29) continue;
        const auto& s = segment(seg, a.handle);
        const int limit = 1 + n / 22;
        int mismatch = 0;
        for (int i = from; i < to; ++i) {
            mismatch += base_code[uint8_t(seq[i])] != base_code[uint8_t(base(s, a.handle, i - a.begin))];
            if (mismatch > limit) break;
        }
        if (mismatch > limit) continue;
        a.score = n - 8 * mismatch;
        a.mismatch = mismatch;
        best = std::max(best, a.score);
        result[found++] = a;
    }
    result.resize(found);
    // A short partial placement can still be the best explanation of one end.
    result.erase(std::remove_if(result.begin(), result.end(), [&](auto a) {
        return a.score < 25 || (a.score + 85 < best && a.mismatch > 1);
    }), result.end());
    std::sort(result.begin(), result.end(), [](auto a, auto b) {
        return std::pair{a.begin, a.end} < std::pair{b.begin, b.end};
    });
}

u64 edge_key(u32 from, u32 to) { return (u64(from) << 32) | to; }

u64 mate_key(u64 key) { return edge_key(u32(key) ^ 1, u32(key >> 32) ^ 1); }

bool compatible_overlap(const std::vector<ShortSegment>& segments, u32 from, u32 to, unsigned overlap) {
    const auto& a = segment(segments, from);
    const auto& b = segment(segments, to);
    if (overlap >= std::min(a.sequence.size(), b.sequence.size())) return false;
    if (!(from & 1) && !(to & 1))
        return a.sequence.compare(a.sequence.size() - overlap, overlap, b.sequence, 0, overlap) == 0;
    for (unsigned i = 0; i < overlap; ++i)
        if (base(a, from, a.sequence.size() - overlap + i) != base(b, to, i)) return false;
    return true;
}

struct Bridge {
    u64 key;
    std::string insert;
    int gap;
    bool trusted;
};

struct Record {
    u64 key;
    u32 offset;
    int16_t gap;
    uint8_t trusted, worker;
};

struct Mate {
    u64 key;
    int steps;
};

struct Votes {
    std::string inserts;
    std::array<std::vector<Record>, vote_bins> bridges;
    std::array<std::vector<Mate>, vote_bins> mates;
    std::array<size_t, 2001> inserts_seen{};
};

struct TailEvidence {
    u32 handle, offset;
    uint16_t length;
    uint8_t worker;
};

struct Tails {
    std::string bases;
    std::array<std::vector<TailEvidence>, vote_bins> bins;
};

void take_tails(const Read& r, const std::vector<Placement>& places, std::vector<uint8_t>& counts,
                Tails& tails, unsigned worker) {
    const int size = r.sequence.size();
    for (const auto& p : places) {
        const int observed = p.end - std::max(0, p.begin);
        if (p.end < 32 || observed < 32 || size - p.end < 23 || p.mismatch > 1 + observed / 40) continue;
        int n = std::min(256, size - p.end);
        while (n > 0 && (r.quality[p.end + n - 1] < 53 || base_code[uint8_t(r.sequence[p.end + n - 1])] >= 4))
            --n;
        if (n < 23 || tails.bases.size() + n >= std::numeric_limits<u32>::max()) continue;
        // A fixed budget per face prevents high-depth repeats from storing the library.
        std::atomic_ref<uint8_t> count(counts[p.handle]);
        uint8_t old = count.load(std::memory_order_relaxed);
        while (old < 14 && !count.compare_exchange_weak(old, uint8_t(old + 1), std::memory_order_relaxed)) {}
        if (old >= 14) continue;
        const u32 offset = tails.bases.size();
        for (int i = 0; i < n; ++i) {
            const unsigned base = base_code[uint8_t(r.sequence[p.end + i])];
            const unsigned phred = std::clamp(int(uint8_t(r.quality[p.end + i])) - 33, 0, 62);
            tails.bases += char(base < 4 ? (phred << 2) | base : 255);
        }
        tails.bins[mix(p.handle) & (vote_bins - 1)].push_back({p.handle, offset, uint16_t(n), uint8_t(worker)});
    }
}

size_t bin_of(u64 key) { return mix(key) & (vote_bins - 1); }

bool add_bridge(std::vector<Bridge>& out, u32 from, u32 to, int gap, std::string sequence, bool trusted,
                const std::vector<ShortSegment>& segments) {
    if ((from >> 1) == (to >> 1) || gap < -420 || gap > 1100) return false;
    for (char& c : sequence) {
        const unsigned b = base_code[uint8_t(c)];
        if (b >= 4) return false;
        c = bases[b];
    }
    if (gap < 0 && !compatible_overlap(segments, from, to, -gap)) return false;
    u64 key = edge_key(from, to);
    const u64 reverse = mate_key(key);
    if (key > reverse) {
        key = reverse;
        sequence = reverse_sequence(sequence);
    }
    for (auto& b : out) {
        if (b.key != key || b.gap != gap) continue;
        if (trusted && !b.trusted) b = {key, std::move(sequence), gap, trusted};
        return true;
    }
    out.push_back({key, std::move(sequence), gap, trusted});
    return true;
}

bool trust_gap(std::string_view quality) {
    unsigned risk = 0;
    for (const unsigned char c : quality) {
        const int q = c - 33;
        if (q < (quality.size() <= 6 ? 17 : 23)) return false;
        risk += 128 >> std::min(7, std::max(0, (q - 22) / 3));
    }
    return risk <= 2100;
}

void read_bridges(const Read& read, const std::vector<Placement>& v, std::vector<Bridge>& bridges,
                  const std::vector<ShortSegment>& seg) {
    const int n = read.sequence.size();
    std::array<size_t, 60> after{};
    for (size_t j = 0; j < v.size(); ++j) {
        const auto& a = v[j];
        if (a.end < 32 || a.end > n - 17) continue;
        size_t count = 0;
        for (size_t k = j + 1; k < v.size(); ++k) {
            const auto& b = v[k];
            if (b.begin - a.begin < 16 || b.end - a.end < 16 || b.begin < 16 || b.begin > n - 32) continue;
            if (std::min(a.end, b.begin) - std::max(0, a.begin) < 22 ||
                std::min(b.end, n) - std::max(a.end, b.begin) < 22) continue;
            after[count++] = k;
        }
        for (size_t i = 0; i < count; ++i) {
            const auto& b = v[after[i]];
            bool skipped = false;
            for (size_t k = 0; k < i; ++k) {
                const auto& between = v[after[k]];
                if (between.begin + 18 < b.begin && between.end + 18 < b.end &&
                    between.score >= 25 && between.mismatch <= 2) skipped = true;
            }
            if (skipped) continue;
            const int gap = b.begin - a.end;
            const auto n = std::max(0, gap);
            const bool good = gap <= 0 || trust_gap(std::string_view(read.quality).substr(a.end, n));
            if (!good && n > 90) continue;
            add_bridge(bridges, a.handle, b.handle, gap, read.sequence.substr(a.end, n), good, seg);
        }
    }
}

struct FragmentScratch {
    std::vector<Placement> left, right;
    std::vector<Bridge> bridges;
    std::vector<Mate> hints;
};

void process_fragment(const Read& a, const Read& b, const ShortIndex& idx,
                      const std::vector<ShortSegment>& seg, Votes& votes, unsigned worker,
                      FragmentScratch& scratch, Tails& tails, std::vector<uint8_t>& tail_counts) {
    auto& [left, right, bridges, hints] = scratch;
    bridges.clear();
    hints.clear();
    placements(a, idx, seg, left);
    placements(b, idx, seg, right);
    take_tails(a, left, tail_counts, tails, worker);
    take_tails(b, right, tail_counts, tails, worker);
    if (left.size() > 1) read_bridges(a, left, bridges, seg);
    if (right.size() > 1) read_bridges(b, right, bridges, seg);

    int overlap = -1;
    bool measured = false;
    std::string reversed;
    for (const auto& first : left) for (const auto& second : right) {
        if (first.handle == (second.handle ^ 1)) {
            const int length = first.end + second.end - segment(seg, first.handle).sequence.size();
            if (!measured && length >= 65 && length <= 2000 && first.score >= 52 && second.score >= 52) {
                ++votes.inserts_seen[length];
                measured = true;
            }
            continue;
        }
        if ((first.handle >> 1) == (second.handle >> 1) || first.end < 29 || second.end < 29 ||
            first.end + second.end > 1900 || first.score < 29 || second.score < 29) continue;
        const u32 from = first.handle, to = second.handle ^ 1;
        const u64 raw = edge_key(from, to);
        const u64 key = std::min(raw, mate_key(raw));
        if (std::none_of(hints.begin(), hints.end(), [&](const Mate& m) { return m.key == key; })) {
            hints.push_back({key, first.end + second.end});
        }
        if (first.end + second.end > int(a.sequence.size() + b.sequence.size()) + 350) continue;
        if (overlap < 0) {
            reversed = reverse_sequence(b.sequence);
            overlap = a.overlap ? a.overlap : paired_overlap(a.sequence, reversed);
        }
        if (!overlap) continue;
        const int n = a.sequence.size(), m = b.sequence.size(), insert = n + m - overlap;
        const int aa = first.end, bb = insert - second.end;
        const int end_a = std::max(0, first.begin), begin_b = insert - std::max(0, second.begin);
        if (aa > insert || bb < 0 || std::min(aa, bb) - end_a < 21 ||
            begin_b - std::max(aa, bb) < 21 || (bb - aa) < -420) continue;
        std::string middle, quality;
        for (int i = aa; i < bb; ++i) {
            const int j = i - (n - overlap);
            const bool one = i < n, two = j >= 0;
            if (one && two && a.sequence[i] == reversed[j]) {
                middle += a.sequence[i];
                quality += char(std::min(73, std::max(a.quality[i], b.quality[m - 1 - j]) + 6));
            } else if (one && (!two || a.quality[i] > b.quality[m - 1 - j])) {
                middle += a.sequence[i];
                quality += a.quality[i];
            } else {
                middle += reversed[j];
                quality += b.quality[m - 1 - j];
            }
        }
        add_bridge(bridges, from, to, bb - aa, std::move(middle), trust_gap(quality), seg);
    }

    for (const auto& observation : bridges) {
        if (votes.inserts.size() + observation.insert.size() >= std::numeric_limits<u32>::max())
            throw std::runtime_error("too much read bridge sequence in one worker");
        const u32 offset = votes.inserts.size();
        votes.inserts += observation.insert;
        votes.bridges[bin_of(observation.key)].push_back({observation.key, offset, int16_t(observation.gap),
                                                        uint8_t(observation.trusted), uint8_t(worker)});
    }
    for (const auto& hint : hints) votes.mates[bin_of(hint.key)].push_back(hint);
}

struct Library {
    int median = 0, lower = 0, upper = 0;
};

Library estimate_library(const std::vector<Votes>& workers) {
    std::array<size_t, 2001> lengths{};
    for (const auto& w : workers)
        for (size_t i = 0; i < lengths.size(); ++i) lengths[i] += w.inserts_seen[i];
    const size_t total = std::accumulate(lengths.begin(), lengths.end(), size_t(0));
    if (total < 15) return {};
    auto percentile = [&](double fraction) {
        size_t n = 0;
        for (size_t i = 0; i < lengths.size(); ++i) {
            n += lengths[i];
            if (n > total * fraction) return int(i);
        }
        return 2000;
    };
    const int median = percentile(0.5);
    const int lower = std::min(median - 31, percentile(0.04) - 10);
    const int upper = std::max(median + 31, percentile(0.96) + 10);
    return {median, std::max(60, lower), std::min(1500, upper)};
}

struct Join {
    u64 key;
    std::string sequence;
    int gap;
    float strength;
    unsigned direct;
};

unsigned pair_support(const Mate* first, const Mate* last, const Library& lib, int gap) {
    if (!lib.median) return 0;
    unsigned count = 0;
    for (auto f = first; f != last; ++f) {
        const int insert = f->steps + gap;
        count += insert >= lib.lower && insert <= lib.upper;
    }
    return count;
}

void append_short(std::string& out, const std::vector<ShortSegment>& seg, u32 h, size_t begin) {
    const auto& s = segment(seg, h).sequence;
    if (!(h & 1)) {
        out.append(s, begin, std::string::npos);
        return;
    }
    for (size_t j = s.size() - begin; j; --j) out += bases[base_code[uint8_t(s[j - 1])] ^ 3];
}

struct Route {
    int gap = 0;
    std::string seq;
    unsigned mates = 0;
};

struct Tail {
    u32 handle;
    unsigned multiply_covered;
    std::string sequence;
};

struct TailCatalog {
    std::vector<Tail> tails;
    std::vector<u32> index;

    const Tail* find(u32 handle) const {
        const auto i = index[handle];
        return i == no_segment ? nullptr : &tails[i];
    }
};

Join confirm_tail(const Tail& a, const Tail& b, std::string_view left, std::string_view raw_right,
                  int gap, const std::vector<ShortSegment>& seg, bool mates = false);

float insert_fit(const Mate* first, const Mate* last, const Library& lib, int gap) {
    if (!lib.median) return 0;
    float fit = 0;
    for (; first != last; ++first) {
        const int n = first->steps + gap;
        if (n < lib.lower || n > lib.upper) continue;
        const int scale = n < lib.median ? lib.median - lib.lower : lib.upper - lib.median;
        fit += 1.0f + 0.75f * (1.0f - float(std::abs(n - lib.median)) / std::max(1, scale));
    }
    return fit;
}

struct Patch {
    int gap = 0;
    std::string sequence;
    unsigned pairs = 0;
    float fit = 0;
};

class PatchChoice {
public:
    void add(Patch p) {
        if (p.pairs < 2) return;
        if (best_.fit && p.gap == best_.gap && p.sequence == best_.sequence) return;
        if (p.fit > best_.fit) {
            alternate_ = std::max(alternate_, best_.fit);
            best_ = std::move(p);
        } else {
            alternate_ = std::max(alternate_, p.fit);
        }
    }

    Patch get() {
        if (alternate_ > 0 && (best_.fit < alternate_ * 1.48f || best_.fit < alternate_ + 1.85f)) return {};
        return std::move(best_);
    }

private:
    Patch best_;
    float alternate_ = 0;
};

Patch overlap_patch(u32 from, u32 to, const std::vector<ShortSegment>& seg, const Mate* mates,
                    const Mate* end, const Library& lib, const TailCatalog& tails) {
    PatchChoice result;
    const auto& a = segment(seg, from);
    const auto& b = segment(seg, to);
    const unsigned upper = std::min<size_t>(112, std::min(a.sequence.size(), b.sequence.size()) - 22);
    u64 left = 0, right = 0;
    constexpr unsigned k = 17;
    const u64 mask = (u64(1) << (2 * k)) - 1;
    for (unsigned i = 0; i < k; ++i) right = (right << 2) | base_code[uint8_t(base(b, to, i))];
    for (size_t i = a.sequence.size() - upper; i < a.sequence.size(); ++i) {
        left = ((left << 2) | base_code[uint8_t(base(a, from, i))]) & mask;
        if (i + 1 < a.sequence.size() - upper + k || left != right) continue;
        const int n = int(a.sequence.size() - i + k - 1);
        if (n < 22) break;
        const unsigned pairs = pair_support(mates, end, lib, -n);
        if (pairs < 2 || !compatible_overlap(seg, from, to, n)) continue;
        result.add({-n, {}, pairs, insert_fit(mates, end, lib, -n)});
    }

    const auto* one = tails.find(from);
    const auto* two = tails.find(to ^ 1);
    if (!one || !two) return result.get();
    const auto& left_tail = one->sequence;
    const auto& right_tail = two->sequence;
    const std::string reverse = reverse_sequence(right_tail);
    std::array<bool, 512> tried{};
    for (size_t i = 0; i + k <= reverse.size(); i += 3) {
        const auto needle = std::string_view(reverse).substr(i, k);
        size_t p = left_tail.find(needle);
        while (p != std::string::npos) {
            const int gap = int(p) + int(reverse.size()) - int(i);
            p = left_tail.find(needle, p + 1);
            if (gap < 17 || gap >= int(tried.size()) || tried[gap]) continue;
            tried[gap] = true;
            const unsigned pairs = pair_support(mates, end, lib, gap);
            if (pairs < 2) continue;
            const auto patch = confirm_tail(*one, *two, left_tail, right_tail, gap, seg, true);
            if (patch.strength <= 0) continue;
            result.add({gap, patch.sequence, pairs, insert_fit(mates, end, lib, gap)});
        }
    }
    return result.get();
}

class RouteSearch {
public:
    RouteSearch(const std::vector<ShortSegment>& seg, u32 target, const Mate* first, const Mate* last,
                const Library& library, int overlap)
        : seg_(seg), target_(target), mate_first_(first), mate_last_(last), library_(library),
          overlap_(overlap) {
        int steps = 2000;
        for (auto mate = first; mate != last; ++mate) steps = std::min(steps, mate->steps);
        max_extension_ = std::min(680, library_.upper - steps + overlap_);
    }

    Route find(u32 from) {
        path_.push_back(from);
        dfs(from, 0);
        if (states_ >= 190) return {};
        const auto selected = choices_.get();
        return {selected.gap, selected.sequence, selected.pairs};
    }

private:
    void dfs(u32 current, int length) {
        if (states_++ >= 190) return;
        if (int(path_.size()) > 23) return;
        for (u32 to : segment(seg_, current).exits[current & 1]) {
            if (to == no_segment || (to >> 1) == (current >> 1)) continue;
            if (to == target_) {
                const int gap = length - overlap_;
                const unsigned support = pair_support(mate_first_, mate_last_, library_, gap);
                if (support < 2) continue;
                std::string middle;
                if (gap > 0) {
                    for (size_t j = 1; j < path_.size(); ++j) append_short(middle, seg_, path_[j], overlap_);
                    middle.resize(gap);
                }
                choices_.add({gap, std::move(middle), support, insert_fit(mate_first_, mate_last_, library_, gap)});
                continue;
            }
            const int span = segment(seg_, to).sequence.size();
            if (span >= 460 || span <= overlap_ || length + span - overlap_ > max_extension_) continue;
            bool seen = false;
            for (u32 id : path_) if ((id >> 1) == (to >> 1)) seen = true;
            if (seen) continue;
            path_.push_back(to);
            dfs(to, length + span - overlap_);
            path_.pop_back();
        }
    }

    const std::vector<ShortSegment>& seg_;
    u32 target_;
    const Mate* mate_first_;
    const Mate* mate_last_;
    Library library_;
    int overlap_, max_extension_;
    unsigned states_ = 0;
    std::vector<u32> path_;
    PatchChoice choices_;
};

Join supported_join(u64 key, const Record* first, const Record* last, const Mate* mates,
                    const Mate* end, const std::vector<Votes>& workers, const Library& lib,
                    const std::vector<ShortSegment>& segments, int overlap, const TailCatalog& tails) {
    const Record* start = first;
    int gap = 0;
    unsigned count = 0, trusted = 0;
    unsigned previous_weight = 0;
    for (auto i = first; i != last;) {
        auto j = i + 1;
        unsigned good = i->trusted;
        while (j != last && j->gap == i->gap) good += (j++)->trusted;
        const unsigned n = j - i, weight = 2 * n + good;
        if (weight > 2 * count + trusted) {
            previous_weight = 2 * count + trusted;
            start = i;
            gap = i->gap;
            count = n;
            trusted = good;
        } else {
            previous_weight = std::max(previous_weight, weight);
        }
        i = j;
    }
    if (previous_weight * 1.45f >= 2 * count + trusted && previous_weight) count = 0;
    const u32 from = key >> 32, to = u32(key);
    const float from_depth = segment(segments, from).depth, to_depth = segment(segments, to).depth;
    const bool compatible_depth = std::max(from_depth, to_depth) <= 5.5f * std::min(from_depth, to_depth) + 1.6f;
    Route route;
    if (lib.median && end - mates >= 2 && (!count || (gap > 0 && !trusted))) {
        RouteSearch search(segments, to, mates, end, lib, overlap);
        route = search.find(from);
    }
    if (route.mates >= (compatible_depth ? 2u : 3u) && (!count || (gap == route.gap && !trusted))) {
        return {key, std::move(route.seq), route.gap, 2.0f + 1.5f * std::min(route.mates, 16u), 0};
    }
    if (!count || (!trusted && count < 2) || (!compatible_depth && count < 2 && end - mates < 2)) {
        if (lib.median && end - mates >= 2) {
            auto patch = overlap_patch(from, to, segments, mates, end, lib, tails);
            if (patch.pairs >= (compatible_depth ? 2u : 3u))
                return {key, std::move(patch.sequence), patch.gap, 1.1f + 1.5f * std::min(patch.pairs, 16u), 0};
        }
        return {key, {}, 0, 0, 0};
    }

    std::string seq;
    if (gap > 0) {
        seq.resize(gap);
        for (int i = 0; i < gap; ++i) {
            std::array<unsigned, 4> weights{};
            for (unsigned k = 0; k < count; ++k) {
                const auto& vote = start[k];
                const unsigned b = base_code[uint8_t(workers[vote.worker].inserts[vote.offset + i])];
                weights[b] += vote.trusted ? 2 : 1;
            }
            const auto winner = std::max_element(weights.begin(), weights.end());
            if (*winner * 2 <= count + trusted) return {key, {}, 0, 0, 0};
            seq[i] = bases[winner - weights.begin()];
        }
    }
    const auto m = pair_support(mates, end, lib, gap);
    const float strength = 3.2f * std::min(24u, count) + 0.7f * std::min(16u, trusted)
                           + 0.8f * std::min(16u, m);
    return {key, std::move(seq), gap, strength, count};
}

Tail combine_tails(const TailEvidence* first, const TailEvidence* last, const std::vector<Tails>& workers) {
    Tail tail{first->handle, 0, {}};
    bool multiple = true;
    std::array<uint8_t, 14> mistakes{};
    for (unsigned pos = 0; pos < 256; ++pos) {
        std::array<unsigned, 4> counts{}, votes{};
        for (auto e = first; e != last; ++e) {
            if (e->length <= pos || mistakes[e - first] > 1) continue;
            const unsigned entry = uint8_t(workers[e->worker].bases[e->offset + pos]);
            if (entry == 255 || (entry >> 2) < 15) continue;
            ++counts[entry & 3];
            votes[entry & 3] += std::min(42u, (entry >> 2));
        }
        const unsigned best = std::max_element(votes.begin(), votes.end()) - votes.begin();
        const unsigned total = std::accumulate(votes.begin(), votes.end(), 0u);
        if (votes[best] < (counts[best] >= 2 ? 32u : 25u) || votes[best] * 100 < 67 * total)
            break;
        for (auto e = first; e != last; ++e) {
            if (e->length <= pos) continue;
            const unsigned code = uint8_t(workers[e->worker].bases[e->offset + pos]);
            if ((code & 3) != best && (code >> 2) > 21 && code != 255) ++mistakes[e - first];
        }
        tail.sequence += bases[best];
        multiple = multiple && counts[best] >= 2;
        if (multiple) tail.multiply_covered = tail.sequence.size();
    }
    return tail;
}

std::vector<Tail> collect_tails(std::vector<Tails>& workers, unsigned threads) {
    std::array<std::vector<Tail>, vote_bins> groups;
    parallel(threads, vote_bins, [&](unsigned, size_t bin) {
        size_t n = 0;
        for (auto& w : workers) n += w.bins[bin].size();
        std::vector<TailEvidence> records;
        records.reserve(n);
        for (auto& w : workers) {
            records.insert(records.end(), w.bins[bin].begin(), w.bins[bin].end());
            std::vector<TailEvidence>().swap(w.bins[bin]);
        }
        std::sort(records.begin(), records.end(), [](auto a, auto b) { return a.handle < b.handle; });
        for (size_t i = 0; i < records.size();) {
            size_t j = i + 1;
            while (j < records.size() && records[j].handle == records[i].handle) ++j;
            auto tail = combine_tails(records.data() + i, records.data() + j, workers);
            if (tail.sequence.size() >= 25) groups[bin].push_back(std::move(tail));
            i = j;
        }
    });
    workers.clear();
    size_t n = 0;
    for (const auto& group : groups) n += group.size();
    std::vector<Tail> result;
    result.reserve(n);
    for (auto& group : groups) std::move(group.begin(), group.end(), std::back_inserter(result));
    return result;
}

Join confirm_tail(const Tail& a, const Tail& b, std::string_view left, std::string_view raw_right,
                  int gap, const std::vector<ShortSegment>& seg, bool mates) {
    const int m = left.size(), n = raw_right.size();
    const int lo = std::max(0, gap - n), hi = std::min(gap, m);
    const unsigned paired_span = hi > lo ? hi - lo : 0;
    const unsigned votes = (a.multiply_covered >= unsigned(hi)) + (b.multiply_covered >= unsigned(gap - lo));
    const unsigned minimum = mates ? (votes ? 18u : 22u) : (votes == 2 ? 24u : votes == 1 ? 27u : 32u);
    if (paired_span < minimum || gap > m + n || gap <= 0) return {};
    const u32 from = a.handle, to = b.handle ^ 1;
    const auto& sa = segment(seg, from);
    const auto& sb = segment(seg, to);
    const auto right = [&](int x) { return bases[base_code[uint8_t(raw_right[gap - x - 1])] ^ 3]; };
    const int left_end = std::max(-int(std::min<size_t>(45, sa.sequence.size())), gap - n);
    const int right_end = std::min<int>(m, gap + std::min<size_t>(45, sb.sequence.size()));
    unsigned edits = 0;
    for (int i = left_end; i < right_end; ++i) {
        const char x = i >= 0 ? left[i] : base(sa, from, int(sa.sequence.size()) + i);
        const char y = i < gap ? right(i) : base(sb, to, i - gap);
        edits += x != y;
        if (edits > (votes == 2 || paired_span >= 42 ? 1u : 0u)) return {};
    }
    std::string sequence;
    sequence.reserve(gap);
    for (int i = 0; i < gap; ++i) {
        if (i < m && (gap - i > n || i < int(a.multiply_covered) || gap - i > int(b.multiply_covered)))
            sequence += left[i];
        else sequence += right(i);
    }
    return {edge_key(from, to), std::move(sequence), gap, 2.8f + 0.48f * votes + paired_span * 0.017f, 0};
}

std::vector<Join> tail_joins(std::vector<Tail> tails, const std::vector<ShortSegment>& segments, unsigned threads) {
    std::vector<ShortSegment> index_input;
    index_input.reserve(tails.size());
    for (auto& tail : tails) index_input.push_back({std::move(tail.sequence), 0});
    ShortIndex index(index_input, threads, 800, 24);
    constexpr size_t block = 256;
    std::vector<std::vector<Join>> candidates(threads);
    parallel(threads, (tails.size() + block - 1) / block, [&](unsigned t, size_t batch) {
        std::vector<std::pair<u32, int>> possibilities;
        auto& result = candidates[t];
        for (size_t i = batch * block; i < std::min((batch + 1) * block, tails.size()); ++i) {
            const auto& a = tails[i];
            const auto& left = index_input[i].sequence;
            possibilities.clear();
            seeds(left, 0, [&](u64 hash, u32 offset, bool reverse) {
                index.visit(hash, [&](const EndSeed& seed) {
                    const auto& b = tails[seed.id];
                    if ((a.handle >> 1) == (b.handle >> 1) || a.handle > b.handle ||
                        bool(seed.place & 1) == reverse) return;
                    const int gap = offset + (seed.place >> 1) + seed_k;
                    if (possibilities.size() < 100) possibilities.emplace_back(seed.id, gap);
                });
            });
            if (possibilities.size() >= 100) continue;
            std::sort(possibilities.begin(), possibilities.end());
            for (size_t k = 0; k < possibilities.size();) {
                const auto [target, gap] = possibilities[k];
                do { ++k; } while (k < possibilities.size() && possibilities[k] == possibilities[k - 1]);
                auto join = confirm_tail(a, tails[target], left, index_input[target].sequence, gap, segments);
                if (join.strength > 0) result.push_back(std::move(join));
            }
        }
    });
    size_t n = 0;
    for (const auto& v : candidates) n += v.size();
    std::vector<Join> result;
    result.reserve(n);
    for (auto& v : candidates) std::move(v.begin(), v.end(), std::back_inserter(result));
    return result;
}

std::vector<std::string> traverse(std::vector<ShortSegment>& segments, const std::vector<Join>& links) {
    struct Choice {
        u32 link = no_segment;
        float alternate = 0;
    };
    std::vector<Choice> facing(segments.size() * 2);
    auto offer = [&](u32 i, u32 handle) {
        auto& place = facing[handle];
        const auto& current = links[i];
        if (place.link == no_segment || links[place.link].strength < current.strength) {
            if (place.link != no_segment) place.alternate = links[place.link].strength;
            place.link = i;
        } else {
            place.alternate = std::max(place.alternate, current.strength);
        }
    };
    for (u32 i = 0; i < links.size(); ++i) {
        offer(i, links[i].key >> 32);
        offer(i, u32(links[i].key) ^ 1);
    }

    std::vector<u32> next(facing.size(), no_segment);
    std::vector<u32> steps(facing.size(), no_segment);
    size_t joins = 0;
    for (u32 i = 0; i < links.size(); ++i) {
        const auto& link = links[i];
        const u32 from = link.key >> 32, to = u32(link.key);
        const auto& a = facing[from];
        const auto& b = facing[to ^ 1];
        if (a.link != i || b.link != i) continue;
        const auto alternate = std::max(a.alternate, b.alternate);
        if (alternate > 0 && (link.strength < 1.55f * alternate || link.strength < alternate + 2.7f)) continue;
        next[from] = to;
        next[to ^ 1] = from ^ 1;
        steps[from] = steps[to ^ 1] = i;
        ++joins;
    }
    std::cerr << joins << " reciprocal short-read bridges\n";

    std::vector<uint8_t> used(segments.size());
    std::vector<std::string> result;
    auto visit = [&](u32 start) {
        std::string seq;
        append_short(seq, segments, start, 0);
        u32 handle = start;
        used[handle >> 1] = 1;
        while (next[handle] != no_segment) {
            const u32 to = next[handle];
            const auto& link = links[steps[handle]];
            const int gap = link.gap;
            if (used[to >> 1]) {
                if (to == start && gap < 0 && size_t(-gap) < seq.size()) seq.resize(seq.size() + gap);
                break;
            }
            if (gap > 0) seq += handle == u32(link.key >> 32) ? link.sequence : reverse_sequence(link.sequence);
            append_short(seq, segments, to, gap < 0 ? -gap : 0);
            used[to >> 1] = 1;
            handle = to;
        }
        result.push_back(std::move(seq));
    };
    for (u32 i = 0; i < segments.size(); ++i) {
        if (used[i]) continue;
        if (next[2 * i] == no_segment && next[2 * i + 1] == no_segment) {
            used[i] = 1;
            result.push_back(std::move(segments[i].sequence));
        } else if (next[2 * i + 1] == no_segment) {
            visit(2 * i);
        } else if (next[2 * i] == no_segment) {
            visit(2 * i + 1);
        }
    }
    for (u32 i = 0; i < segments.size(); ++i) if (!used[i]) visit(2 * i);
    return result;
}

}  // namespace

std::vector<std::string> link_short_segments(std::vector<ShortSegment> segments, const Sample& sample,
                                             unsigned threads, unsigned read_length, int k, const ReadCache* cache) {
    std::vector<Votes> workers(threads);
    std::vector<Tails> tail_workers(threads);
    {
        std::vector<uint8_t> tail_counts(segments.size() * 2);
        const ShortIndex index(segments, threads, std::clamp(3 * read_length + 24, 290u, 900u));
        std::vector<FragmentScratch> scratch(threads);
        auto consume = [&](unsigned t, ReadBatch& reads) {
            for (size_t i = 0; i + 1 < reads.size(); i += 2)
                process_fragment(reads[i], reads[i + 1], index, segments, workers[t], t, scratch[t],
                                 tail_workers[t], tail_counts);
        };
        if (cache) cache->distribute(threads, consume);
        else read_batches(sample, threads, true, consume, true, true);
    }
    const Library lib = estimate_library(workers);
    if (lib.median) std::cerr << "paired fragment median " << lib.median << " bp\n";
    TailCatalog catalog{collect_tails(tail_workers, threads), std::vector<u32>(segments.size() * 2, no_segment)};
    for (size_t j = 0; j < catalog.tails.size(); ++j) catalog.index[catalog.tails[j].handle] = j;
    std::vector<std::vector<Join>> groups(vote_bins);
    parallel(threads, vote_bins, [&](unsigned, size_t bin) {
        std::vector<Record> direct;
        std::vector<Mate> mate;
        size_t a = 0, b = 0;
        for (const auto& w : workers) {
            a += w.bridges[bin].size();
            b += w.mates[bin].size();
        }
        direct.reserve(a);
        mate.reserve(b);
        for (auto& w : workers) {
            direct.insert(direct.end(), w.bridges[bin].begin(), w.bridges[bin].end());
            mate.insert(mate.end(), w.mates[bin].begin(), w.mates[bin].end());
            std::vector<Record>().swap(w.bridges[bin]);
            std::vector<Mate>().swap(w.mates[bin]);
        }
        std::sort(direct.begin(), direct.end(), [](auto a, auto b) {
            return std::pair{a.key, a.gap} < std::pair{b.key, b.gap};
        });
        std::sort(mate.begin(), mate.end(), [](auto a, auto b) { return a.key < b.key; });
        size_t i = 0, j = 0;
        auto& links = groups[bin];
        while (i != direct.size() || j != mate.size()) {
            const u64 key = std::min(i < direct.size() ? direct[i].key : ~u64(0),
                                     j < mate.size() ? mate[j].key : ~u64(0));
            const size_t first = i, from = j;
            while (i < direct.size() && direct[i].key == key) ++i;
            while (j < mate.size() && mate[j].key == key) ++j;
            if (first == i && j - from < 2) continue;
            const Record no_direct{};
            const Mate no_mate{};
            const auto* d = direct.empty() ? &no_direct : direct.data();
            const auto* m = mate.empty() ? &no_mate : mate.data();
            auto link = supported_join(key, d + first, d + i, m + from, m + j, workers, lib, segments, k - 1, catalog);
            if (link.strength > 0) links.push_back(std::move(link));
        }
    });
    workers.clear();
    std::vector<Join> links;
    size_t n = 0;
    for (const auto& group : groups) n += group.size();
    links.reserve(n);
    for (auto& group : groups) {
        std::move(group.begin(), group.end(), std::back_inserter(links));
        std::vector<Join>().swap(group);
    }
    std::cerr << links.size() << " supported short-read bridge candidates\n";
    std::vector<uint8_t> reserved(segments.size() * 2);
    for (const auto& link : links) {
        reserved[link.key >> 32] = 1;
        reserved[u32(link.key) ^ 1] = 1;
    }
    auto& tails = catalog.tails;
    tails.erase(std::remove_if(tails.begin(), tails.end(), [&](const Tail& t) { return reserved[t.handle]; }), tails.end());
    std::vector<u32>().swap(catalog.index);
    auto extra = tail_joins(std::move(tails), segments, threads);
    std::cerr << extra.size() << " short-read overhang bridge candidates\n";
    std::move(extra.begin(), extra.end(), std::back_inserter(links));
    return traverse(segments, links);
}

}  // namespace es
