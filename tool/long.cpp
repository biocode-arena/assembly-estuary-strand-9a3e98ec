#include "long.hpp"

#include <cmath>
#include <iostream>
#include <tuple>

namespace es {

void ReadStore::append(unsigned worker, std::string_view sequence) {
    auto& a = arenas_[worker];
    const size_t packed = (sequence.size() + 3) / 4;
    if (a.used + packed + 8 > a.capacity) {
        a.capacity = std::max<size_t>(1 << 22, packed + 8);
        a.blocks.push_back(std::make_unique_for_overwrite<uint8_t[]>(a.capacity));
        a.used = 0;
    }
    uint8_t* out = a.blocks.back().get() + a.used;
    size_t j = 0;
    for (; j + 4 <= sequence.size(); j += 4) {
        unsigned value = 0;
        for (unsigned b = 0; b < 4; ++b)
            value |= (base_code[uint8_t(sequence[j + b])] & 3) << (2 * b);
        out[j / 4] = uint8_t(value);
    }
    if (j < sequence.size()) {
        unsigned value = 0;
        for (unsigned b = 0; j + b < sequence.size(); ++b)
            value |= (base_code[uint8_t(sequence[j + b])] & 3) << (2 * b);
        out[j / 4] = uint8_t(value);
    }
    std::memset(out + packed, 0, 8);
    a.reads.push_back({out, u32(sequence.size())});
    a.used += packed;
}

void ReadStore::finish() {
    size_t count = 0;
    for (const auto& a : arenas_) count += a.reads.size();
    if (count >= size_t(no_read / 2)) throw std::runtime_error("too many long reads");
    reads_.reserve(count);
    for (auto& a : arenas_) {
        reads_.insert(reads_.end(), a.reads.begin(), a.reads.end());
        std::vector<ReadView>().swap(a.reads);
    }
}

namespace {

constexpr u32 index_bits = 10, index_buckets = 1 << index_bits;
constexpr u32 index_mask = index_buckets - 1;

template <class Emit>
void sketch(ReadView read, u32 start, u32 end, const LongParams& p, Emit emit) {
    const unsigned k = p.seed_k, shift = 2 * (k - 1);
    const u64 mask = (u64(1) << (2 * k)) - 1;
    const u64 limit = std::numeric_limits<u64>::max() / p.density;
    u64 forward = 0, reverse = 0;
    if (!p.ont) {
        for (u32 i = start; i < end; ++i) {
            const unsigned b = read.base(i);
            forward = ((forward << 2) | b) & mask;
            reverse = (reverse >> 2) | (u64(b ^ 3) << shift);
            if (i - start + 1 < k) continue;
            const u64 h = mix(std::min(forward, reverse));
            if (h < limit && forward && reverse)
                emit(h, i - k / 2, forward > reverse);
        }
        return;
    }
    std::array<u32, 32> centers;
    u32 runs = 0, i = start;
    while (i < end) {
        const unsigned b = read.base(i);
        u32 j = i + 1;
        while (j < end && read.base(j) == b) ++j;
        centers[runs & 31] = (i + j - 1) / 2;
        ++runs;
        forward = ((forward << 2) | b) & mask;
        reverse = (reverse >> 2) | (u64(b ^ 3) << shift);
        i = j;
        if (runs < k) continue;
        const u64 h = mix(std::min(forward, reverse));
        if (h < limit) emit(h, centers[(runs - 1 - k / 2) & 31], forward > reverse);
    }
}

struct SeedHit {
    u32 key, id, anchor;
};

class EndIndex {
public:
    EndIndex(const ReadStore& reads, const LongParams& p, unsigned threads) : buckets_(index_buckets) {
        using Parts = std::vector<std::vector<SeedHit>>;
        std::vector<Parts> local(threads, Parts(index_buckets));
        constexpr size_t batch = 128;
        parallel(threads, (reads.size() + batch - 1) / batch, [&](unsigned t, size_t group) {
            auto& part = local[t];
            for (u32 id = group * batch; id < std::min(reads.size(), (group + 1) * batch); ++id) {
                const auto read = reads[id];
                auto emit = [&](u64 hash, u32 pos, bool rev) {
                    part[hash & index_mask].push_back({u32(hash >> index_bits), id, (pos << 1) | rev});
                };
                const u32 span = p.end_window + p.seed_k;
                if (read.length <= span * 2) {
                    sketch(read, 0, read.length, p, emit);
                } else {
                    sketch(read, 0, span, p, emit);
                    sketch(read, read.length - span, read.length, p, emit);
                }
            }
        });

        size_t entries = 0;
        for (const auto& part : local) for (const auto& bin : part) entries += bin.size();
        const size_t desired = std::max<size_t>(128, entries / (12 * index_buckets));
        directory_bits_ = std::clamp<int>(std::bit_width(desired), 7, 16);

        parallel(threads, index_buckets, [&](unsigned, size_t i) {
            auto& bucket = buckets_[i];
            size_t count = 0;
            for (const auto& part : local) count += part[i].size();
            bucket.hits.reserve(count);
            for (auto& part : local) {
                bucket.hits.insert(bucket.hits.end(), part[i].begin(), part[i].end());
                std::vector<SeedHit>().swap(part[i]);
            }
            std::sort(bucket.hits.begin(), bucket.hits.end(), [](const SeedHit& a, const SeedHit& b) {
                return a.key < b.key;
            });

            const unsigned directory_size = 1u << directory_bits_;
            bucket.directory.resize(directory_size + 1);
            unsigned j = 0;
            for (u32 n = 0; n < bucket.hits.size(); ++n) {
                const u32 group = bucket.hits[n].key >> (32 - directory_bits_);
                while (j <= group) bucket.directory[j++] = n;
            }
            while (j <= directory_size) bucket.directory[j++] = bucket.hits.size();
        });
        std::cerr << entries << " long-read endpoint seed occurrences\n";
    }

    template <class Fn> void visit(u64 hash, Fn fn) const {
        constexpr size_t maximum_frequency = 112;
        const auto& bucket = buckets_[hash & index_mask];
        const u32 key = u32(hash >> index_bits);
        const u32 group = key >> (32 - directory_bits_);
        const auto first = bucket.hits.begin() + bucket.directory[group];
        const auto end = bucket.hits.begin() + bucket.directory[group + 1];
        auto it = std::lower_bound(first, end, key, [](const SeedHit& h, u32 w) { return h.key < w; });
        if (end - it > int(maximum_frequency) && (it + maximum_frequency)->key == key) return;
        for (; it != end && it->key == key; ++it) fn(*it);
    }

private:
    struct Bucket {
        std::vector<SeedHit> hits;
        std::vector<u32> directory;
    };
    std::vector<Bucket> buckets_;
    int directory_bits_;
};

struct Cluster {
    int first = 0, last = -1, hits = 0;
    int64_t sum = 0;

    int delta() const { return hits ? sum / hits : 0; }
    int width() const { return last - first; }

    void add(int q, int d) {
        if (!hits) first = q;
        if (last == q) return;
        last = q;
        ++hits;
        sum += d;
    }
};

struct Matches {
    u32 target;
    Cluster cluster[2];
};

class MatchTable {
public:
    void reset() {
        entries_.clear();
        if (slots_.empty()) slots_.resize(1024);
        std::fill(slots_.begin(), slots_.end(), 0);
    }

    void add(u32 target, int q, int offset, int slop) {
        size_t slot = hash(target);
        while (slots_[slot] && entries_[slots_[slot] - 1].target != target)
            slot = (slot + 1) & (slots_.size() - 1);
        if (!slots_[slot]) {
            entries_.push_back({target});
            slots_[slot] = entries_.size();
            if (entries_.size() * 2 == slots_.size()) grow();
            entries_.back().cluster[0].add(q, offset);
            return;
        }
        auto& entry = entries_[slots_[slot] - 1];
        const int a = std::abs(entry.cluster[0].delta() - offset);
        const int b = std::abs(entry.cluster[1].delta() - offset);
        if (a <= slop && (a <= b || !entry.cluster[1].hits)) {
            entry.cluster[0].add(q, offset);
        } else if (!entry.cluster[1].hits || b <= slop) {
            entry.cluster[1].add(q, offset);
        } else if (entry.cluster[1].hits < 3 && q - entry.cluster[1].last > slop) {
            entry.cluster[1] = {};
            entry.cluster[1].add(q, offset);
        }
    }

    const std::vector<Matches>& entries() const { return entries_; }

private:
    size_t hash(u32 target) const {
        return (mix(target) & (slots_.size() - 1));
    }

    void grow() {
        slots_.assign(slots_.size() * 2, 0);
        for (size_t i = 0; i < entries_.size(); ++i) {
            size_t slot = hash(entries_[i].target);
            while (slots_[slot]) slot = (slot + 1) & (slots_.size() - 1);
            slots_[slot] = i + 1;
        }
    }

    std::vector<u32> slots_;
    std::vector<Matches> entries_;
};

struct Overlap {
    u32 target = no_read;
    u32 query_anchor = 0, target_anchor = 0;
    uint16_t score = 0, support = 0;

    int delta() const { return int(query_anchor) - int(target_anchor); }

    Overlap flipped(u32 qlen, u32 tlen) const {
        return {target ^ 1, qlen - query_anchor, tlen - target_anchor, score, support};
    }

    Overlap inverse(u32 query, u32 qlen, u32 tlen) const {
        if (!(target & 1)) return {query, target_anchor, query_anchor, score, support};
        return {query ^ 1, tlen - target_anchor, qlen - query_anchor, score, support};
    }
};

struct Relation {
    Overlap edge;
    int left, right;
};

struct Candidate {
    u32 target;
    int offset, hits, width;
};

struct VerifyScratch {
    PositionIndex lookup;
    MatchTable matches;
    std::vector<Candidate> candidates;
};

void index_read(ReadView r, unsigned k, PositionIndex& lookup) {
    lookup.reset(r.length);
    u32 w = 0;
    const u32 mask = u32((u64(1) << (2 * k)) - 1);
    for (u32 pos = 0; pos < r.length; ++pos) {
        w = ((w << 2) | r.base(pos)) & mask;
        if (pos + 1 >= k) lookup.add(w, pos + 1 - k);
    }
}

Relation verify(ReadView a, ReadView b, const Candidate& c, const LongParams& p,
                const PositionIndex& lookup) {
    const int k = p.verify_k, shift = c.offset;
    const bool reverse = c.target & 1;
    const int first = std::max(0, -shift);
    const int last = std::min(int(b.length), int(a.length) - shift);
    const int span = last - first;
    if (span < int(p.min_overlap)) return {};

    const int tests = std::clamp<int>((span + p.verify_stride - 1) / p.verify_stride, 5, 51);
    const int attempts = p.rough ? 21 : p.ont ? 15 : 4;
    const int tolerance = p.rough ? std::min(1240, 82 + span / 29)
                                  : p.ont ? std::min(950, 58 + span / 42) : std::min(260, 35 + span / 175);
    int hits = 0, found_windows = 0, empty_windows = 0, empties = 0, attempted = 0;
    int prev_q = -1, prev_t = -1;
    int first_q = 0, first_t = 0;
    int best_q = -1, best_t = -1, best_dist = span;
    int first_win = tests, last_win = -1;
    for (int i = 0; i < tests; ++i) {
        const int place = first + 34 + (span - 68) * i / (tests - 1);
        int anchor_q = -1, anchor_t = -1, choice = 100000;
        for (int j = 0; j < attempts; ++j) {
            const int n = ((j & 1) ? 1 : -1) * ((j + 1) / 2) * (p.ont ? 13 : 17);
            const int offset = place + n;
            if (offset < std::max(0, first - tolerance) || offset + k > std::min(int(b.length), last + tolerance)) continue;
            const int expected = offset + (prev_q < 0 ? shift : prev_q - prev_t);
            const u32 word = u32(b.word(offset, k, reverse));
            ++attempted;
            const int reach = prev_q < 0 ? tolerance
                                         : std::min(tolerance, int(p.start_slop) + (offset - prev_t) / (p.ont ? 9 : 27));
            const int pos = lookup.nearest(word, expected, reach, std::max(0, prev_q + 1));
            if (pos < 0 || std::abs(pos - offset - shift) > tolerance * 2) continue;
            if (prev_t >= 0 && offset <= prev_t) continue;
            ++hits;
            const int diff = std::abs(n) + std::abs(pos - expected) / 2;
            if (diff < choice) {
                choice = diff;
                anchor_q = pos;
                anchor_t = offset;
            }
        }
        if (anchor_q < 0) {
            empty_windows = std::max(empty_windows, ++empties);
            continue;
        }
        empties = 0;
        if (prev_q < 0) {
            first_q = anchor_q;
            first_t = anchor_t;
            first_win = i;
        }
        last_win = i;
        prev_q = anchor_q;
        prev_t = anchor_t;
        ++found_windows;
        const int distance = std::abs(anchor_t - (first + span / 2));
        if (distance < best_dist) {
            best_dist = distance;
            best_q = anchor_q;
            best_t = anchor_t;
        }
    }
    const unsigned score = attempted ? 1000 * hits / attempted : 0;
    if (best_q < 0 || found_windows * 100 < tests * (p.rough ? 63 : p.ont ? 71 : 77) ||
        empty_windows > (p.rough ? 4 : p.ont ? 3 : 2) ||
        first_win > 1 || last_win < tests - 2 ||
        score < (p.rough ? 88u : p.ont ? 130u : 510u)) return {};
    if (prev_t - first_t < span * 0.63 || prev_q - first_q < span * 0.60) return {};
    return {{c.target, u32(best_q + k / 2), u32(best_t + k / 2), uint16_t(score),
             uint16_t(std::min(65535, c.hits))}, first_q - first_t,
            int(b.length) - prev_t - (int(a.length) - prev_q)};
}

size_t expected_span(ReadView a, ReadView b, int offset) {
    return size_t(std::max(0, std::min(int(a.length), int(b.length) + offset) - std::max(0, offset)));
}

struct Overlaps {
    explicit Overlaps(size_t n) : extensions(n * 2), parents(n) {}

    void mark_parent(u32 child, Overlap parent, const ReadStore& reads) {
        std::lock_guard<std::mutex> lock(locks[child & (locks.size() - 1)]);
        auto& old = parents[child];
        if (old.target == no_read ||
            std::pair{parent.score / 70, reads[parent.target >> 1].length} >
            std::pair{old.score / 70, reads[old.target >> 1].length}) old = parent;
    }

    std::vector<std::vector<Overlap>> extensions;
    std::vector<Overlap> parents;
    std::array<std::mutex, 4096> locks;
};

bool preferable(Overlap a, Overlap b) {
    return std::tuple{a.score / 65, a.support, a.score} >
           std::tuple{b.score / 65, b.support, b.score};
}

void find_overlaps(u32 id, const ReadStore& reads, const EndIndex& index, const LongParams& p,
                   VerifyScratch& scratch, Overlaps& overlaps) {
    const auto read = reads[id];
    scratch.matches.reset();
    const int diagonal_slop = p.rough ? 78 + read.length / 45
                                     : p.ont ? 55 + read.length / 69 : 28 + read.length / 230;
    sketch(read, 0, read.length, p, [&](u64 hash, u32 q, bool reverse) {
        index.visit(hash, [&](SeedHit hit) {
            if (hit.id == id) return;
            const bool rev = (hit.anchor & 1) != reverse;
            const auto target = reads[hit.id];
            const int pos = rev ? target.length - 1 - (hit.anchor >> 1) : (hit.anchor >> 1);
            const int offset = int(q) - pos;
            if (expected_span(read, target, offset) >= p.min_overlap)
                scratch.matches.add((hit.id << 1) | rev, q, offset, diagonal_slop);
        });
    });

    auto& candidates = scratch.candidates;
    candidates.clear();
    for (const auto& m : scratch.matches.entries()) {
        for (const auto& c : m.cluster) {
            if (c.hits >= (p.ont && !p.rough ? 5 : 4) && c.width() >= 105)
                candidates.push_back({m.target, c.delta(), c.hits, c.width()});
        }
    }
    if (candidates.empty()) return;
    if (candidates.size() > 144) {
        const auto better = [](const Candidate& a, const Candidate& b) {
            return std::pair{a.hits, a.width} > std::pair{b.hits, b.width};
        };
        std::nth_element(candidates.begin(), candidates.begin() + 144, candidates.end(), better);
        candidates.resize(144);
    }
    index_read(read, p.verify_k, scratch.lookup);
    const u32 query = id << 1;
    for (const Candidate& candidate : candidates) {
        const u32 target_id = candidate.target >> 1;
        const auto target = reads[target_id];
        const Relation r = verify(read, target, candidate, p, scratch.lookup);
        if (r.edge.target == no_read) continue;
        const int margin = p.start_slop + std::min(read.length, target.length) / (p.ont ? 315 : 900);
        const int left = r.left, right = r.right;
        const auto priority = std::pair{read.length, id};
        const auto target_priority = std::pair{target.length, target_id};
        const bool confident = r.edge.score >= (p.rough ? 130 : p.ont ? 190 : 620);
        if (confident && left <= margin && right >= -margin && target_priority > priority) {
            overlaps.mark_parent(id, r.edge, reads);
        } else if (confident && left >= -margin && right <= margin && priority > target_priority) {
            overlaps.mark_parent(target_id, r.edge.inverse(query, read.length, target.length), reads);
        } else if (left > int(p.start_slop) && right > int(p.start_slop) && r.edge.delta() > 0) {
            overlaps.extensions[query].push_back(r.edge);
        } else if (left < -int(p.start_slop) && right < -int(p.start_slop)) {
            const auto flip = r.edge.flipped(read.length, target.length);
            if (flip.delta() > 0) overlaps.extensions[query | 1].push_back(flip);
        }
    }
    for (u32 orientation : {query, query | 1}) {
        auto& extensions = overlaps.extensions[orientation];
        if (extensions.size() <= 36) continue;
        std::sort(extensions.begin(), extensions.end(), [](auto a, auto b) {
            return a.delta() < b.delta();
        });
        extensions.resize(36);
    }
}

Overlap mirror(u32 source, Overlap edge, const ReadStore& reads) {
    return {source ^ 1, reads[edge.target >> 1].length - edge.target_anchor,
            reads[source >> 1].length - edge.query_anchor, edge.score, edge.support};
}

void complete_edges(Overlaps& overlaps, const ReadStore& reads, unsigned threads) {
    auto& graph = overlaps.extensions;
    std::vector<uint8_t> original(graph.size());
    for (size_t i = 0; i < graph.size(); ++i) original[i] = graph[i].size();
    for (u32 source = 0; source < graph.size(); ++source) {
        for (unsigned k = 0; k < original[source]; ++k) {
            const auto edge = graph[source][k];
            const u32 j = edge.target ^ 1;
            graph[j].push_back(mirror(source, edge, reads));
        }
    }

    constexpr size_t block = 2048;
    parallel(threads, (graph.size() + block - 1) / block, [&](unsigned, size_t i) {
        for (size_t j = i * block; j < std::min((i + 1) * block, graph.size()); ++j) {
            auto& v = graph[j];
            std::sort(v.begin(), v.end(), [](auto a, auto b) {
                if (a.target != b.target) return a.target < b.target;
                return preferable(a, b);
            });
            v.erase(std::unique(v.begin(), v.end(), [](auto a, auto b) { return a.target == b.target; }), v.end());
        }
    });
}

std::vector<Overlap> reduce_edges(const Overlaps& overlaps, const ReadStore& reads,
                                  unsigned threads, const LongParams& p) {
    const auto& graph = overlaps.extensions;
    auto contains = [&](u32 a, u32 b) -> const Overlap* {
        const auto& list = graph[a];
        auto hit = std::lower_bound(list.begin(), list.end(), b, [](auto e, u32 t) { return e.target < t; });
        return hit != list.end() && hit->target == b ? &*hit : nullptr;
    };

    std::vector<Overlap> picks(graph.size());
    constexpr size_t block = 256;
    parallel(threads, (graph.size() + block - 1) / block, [&](unsigned, size_t i) {
        std::vector<Overlap> candidate, left;
        for (u32 source = i * block; source < std::min((i + 1) * block, graph.size()); ++source) {
            if (overlaps.parents[source >> 1].target != no_read) continue;
            const auto from = reads[source >> 1];
            candidate.clear();
            left.clear();
            u32 max_span = 0;
            unsigned best_score = 0;
            for (const auto& e : graph[source]) {
                if (e.delta() <= 0 || overlaps.parents[e.target >> 1].target != no_read) continue;
                if (contains(e.target ^ 1, source ^ 1) == nullptr) continue;
                candidate.push_back(e);
                max_span = std::max(max_span, u32(expected_span(from, reads[e.target >> 1], e.delta())));
                best_score = std::max<unsigned>(best_score, e.score);
            }
            std::sort(candidate.begin(), candidate.end(), [](auto a, auto b) { return a.delta() < b.delta(); });
            for (size_t j = 0; j < candidate.size(); ++j) {
                const auto e = candidate[j];
                const auto span = expected_span(from, reads[e.target >> 1], e.delta());
                if (span * 2 < max_span && span + 2200 < max_span) continue;
                if (e.score + (p.ont ? 230u : 175u) < best_score && span + 1500 < max_span) continue;
                bool implied = false;
                for (size_t k = 0; k < j; ++k) {
                    const auto m = candidate[k];
                    const auto* finish = contains(m.target, e.target);
                    if (!finish || finish->delta() <= 0) continue;
                    const int bad = std::abs(m.delta() + finish->delta() - e.delta());
                    const int slop = p.ont ? 115 + e.delta() / 28 : 45 + e.delta() / 125;
                    if (bad <= slop && m.score + 150 >= e.score && finish->score + 170 >= e.score) {
                        implied = true;
                        break;
                    }
                }
                if (!implied) left.push_back(e);
            }
            if (left.empty()) continue;
            if (left.size() == 1) {
                picks[source] = left.front();
                continue;
            }
            const auto top = std::max_element(left.begin(), left.end(), [](auto a, auto b) {
                return a.score < b.score;
            });
            bool distinct = true;
            for (const auto& e : left) {
                if (e.target == top->target) continue;
                if (e.score + (p.ont ? 175 : 145) >= top->score) distinct = false;
            }
            if (distinct) picks[source] = *top;
        }
    });
    std::vector<Overlap> reciprocal(picks.size());
    for (u32 source = 0; source < picks.size(); ++source) {
        const auto k = picks[source];
        if (k.target == no_read) continue;
        if (picks[k.target ^ 1].target == (source ^ 1)) {
            // Use the same splice anchor for both orientations of a link.
            reciprocal[source] = source < (k.target ^ 1) ? k : mirror(k.target ^ 1, picks[k.target ^ 1], reads);
        }
    }
    return reciprocal;
}

struct ChainCoordinate {
    int64_t start = 0;
    u32 component = no_read;
    bool reverse = false;
};

size_t extend_through_paths(std::vector<Overlap>& next, const Overlaps& overlaps, const ReadStore& reads,
                            const LongParams& parameters, unsigned threads) {
    std::vector<ChainCoordinate> coordinates(reads.size());
    std::vector<Overlap> resolutions(next.size());
    const auto& graph = overlaps.extensions;
    size_t total = 0;
    for (unsigned round = 0; round < 3; ++round) {
        std::fill(coordinates.begin(), coordinates.end(), ChainCoordinate{});
        auto walk = [&](u32 start) {
            int64_t position = 0;
            u32 current = start;
            while (coordinates[current >> 1].component == no_read) {
                coordinates[current >> 1] = {position, start, bool(current & 1)};
                const auto edge = next[current];
                if (edge.target == no_read || edge.delta() <= 0) break;
                position += edge.delta();
                current = edge.target;
            }
        };
        for (u32 source = 0; source < next.size(); ++source) {
            if (next[source].target != no_read && next[source ^ 1].target == no_read) walk(source);
        }
        for (u32 source = 0; source < next.size(); source += 2)
            if (coordinates[source >> 1].component == no_read) walk(source);

        auto position = [&](u32 handle) {
            const auto& point = coordinates[handle >> 1];
            if (point.reverse == bool(handle & 1)) return point.start;
            return -point.start - reads[handle >> 1].length;
        };

        constexpr size_t batch = 384;
        parallel(threads, (next.size() + batch - 1) / batch, [&](unsigned, size_t i) {
            std::vector<Overlap> viable, ends;
            for (u32 source = i * batch; source < std::min((i + 1) * batch, next.size()); ++source) {
                resolutions[source] = {};
                if (next[source].target != no_read || overlaps.parents[source >> 1].target != no_read ||
                    graph[source].empty()) continue;

                viable.clear();
                ends.clear();
                const u32 component = coordinates[source >> 1].component;
                const auto a = reads[source >> 1];
                size_t longest = 0;
                for (const auto& edge : graph[source]) {
                    if (edge.delta() <= 0 || overlaps.parents[edge.target >> 1].target != no_read) continue;
                    if (coordinates[edge.target >> 1].component == component) continue;
                    const auto span = expected_span(a, reads[edge.target >> 1], edge.delta());
                    if (span < parameters.min_overlap) continue;
                    longest = std::max(longest, span);
                    viable.push_back(edge);
                    if (next[edge.target ^ 1].target == no_read) ends.push_back(edge);
                }
                if (ends.empty() || ends.size() > 9) continue;
                for (const auto& edge : ends) {
                    const auto span = expected_span(a, reads[edge.target >> 1], edge.delta());
                    if (2 * span < longest && span + 2200 < longest) continue;
                    const auto& b = coordinates[edge.target >> 1];
                    const bool strand = b.reverse == bool(edge.target & 1);
                    const int64_t origin = position(edge.target);
                    bool conflicts = false;
                    for (const auto& other : viable) {
                        if (other.target == edge.target) continue;
                        const auto& c = coordinates[other.target >> 1];
                        const auto difference = position(other.target) - origin;
                        const int64_t offset_error = other.delta() - edge.delta() - difference;
                        const int64_t tolerance = parameters.ont ? 135 + std::abs(difference) / 30
                                                                 : 52 + std::abs(difference) / 110;
                        if (b.component == c.component && (c.reverse == bool(other.target & 1)) == strand &&
                            difference >= -tolerance && std::abs(offset_error) <= tolerance) continue;
                        const auto alt = expected_span(a, reads[other.target >> 1], other.delta());
                        if (alt * 2 < span && alt + 2400 < span && other.score < edge.score + 120) continue;
                        conflicts = true;
                        break;
                    }
                    if (!conflicts) {
                        resolutions[source] = edge;
                        break;
                    }
                }
            }
        });
        size_t added = 0;
        for (u32 a = 0; a < resolutions.size(); ++a) {
            const auto e = resolutions[a];
            if (e.target == no_read || a >= (e.target ^ 1)) continue;
            if (resolutions[e.target ^ 1].target != (a ^ 1)) continue;
            const auto back = mirror(a, e, reads);
            if (back.delta() <= 0) continue;
            next[a] = e;
            next[e.target ^ 1] = back;
            ++added;
        }
        total += added;
        if (!added) break;
    }
    return total;
}

struct LayoutPosition {
    int64_t start = 0;
    u32 path = no_read;
    bool reverse = false;
};

struct Layout {
    std::vector<u32> walk;
    std::vector<LongSupport> supports;
    size_t length;
};

std::vector<Layout> make_layouts(const ReadStore& reads, const Overlaps& overlaps,
                                 const std::vector<Overlap>& next, const LongParams& p,
                                 std::vector<LayoutPosition>& locations) {
    std::vector<Layout> paths;
    auto make = [&](u32 source) {
        const u32 index = paths.size();
        paths.push_back({{}, {}, 0});
        auto& path = paths.back();
        int64_t start = 0;
        u32 last = source;
        while (locations[last >> 1].path == no_read) {
            locations[last >> 1] = {start, index, bool(last & 1)};
            path.walk.push_back(last);
            path.supports.push_back({start, last});
            path.length = std::max<size_t>(path.length, start + reads[last >> 1].length);
            const auto edge = next[last];
            if (edge.target == no_read || edge.delta() <= 0) break;
            start += edge.delta();
            last = edge.target;
        }
        if (last == source && path.walk.size() > 1 && start > 0 && size_t(start) < path.length)
            path.length = size_t(start);
    };

    for (u32 i = 0; i < next.size(); ++i) {
        if (next[i].target != no_read && next[i ^ 1].target == no_read && locations[i >> 1].path == no_read)
            make(i);
    }
    for (u32 i = 0; i < next.size(); i += 2) {
        if ((next[i].target != no_read || next[i ^ 1].target != no_read) && locations[i >> 1].path == no_read)
            make(next[i].target == no_read ? i ^ 1 : i);
    }
    const size_t main_paths = paths.size();
    std::vector<u32> order(reads.size());
    std::iota(order.begin(), order.end(), 0u);
    std::stable_sort(order.begin(), order.end(), [&](u32 a, u32 b) {
        return reads[a].length > reads[b].length;
    });
    std::vector<u32> daughters(reads.size());
    for (auto parent : overlaps.parents)
        if (parent.target != no_read) ++daughters[parent.target >> 1];

    auto project = [&](u32 id, u32 source, Overlap edge) -> LayoutPosition {
        if (edge.target == no_read) return {};
        const u32 parent = edge.target >> 1;
        auto place = locations[parent];
        if (place.path == no_read) return {};
        const bool flip = place.reverse != bool(edge.target & 1);
        const int offset = !flip ? -edge.delta()
                                 : int(reads[parent].length) - int(reads[id].length) + edge.delta();
        place.start += offset;
        place.reverse = flip != bool(source & 1);
        return place;
    };
    auto span = [&](u32 id, const LayoutPosition& loc) {
        if (loc.path == no_read) return int64_t(0);
        return std::min<int64_t>(paths[loc.path].length, loc.start + reads[id].length)
               - std::max<int64_t>(0, loc.start);
    };

    auto place_on_path = [&](u32 id, bool main_only) {
        LayoutPosition place = project(id, id << 1, overlaps.parents[id]);
        auto best = span(id, place);
        for (u32 source : {id << 1, (id << 1) | 1}) {
            for (const auto& edge : overlaps.extensions[source]) {
                const auto candidate = project(id, source, edge);
                if (main_only && candidate.path >= main_paths) continue;
                const auto n = span(id, candidate);
                if (n > best && n >= reads[id].length * 0.73) {
                    place = candidate;
                    best = n;
                }
            }
        }
        return place;
    };

    for (u32 id : order) {
        if (locations[id].path != no_read) continue;
        const auto place = place_on_path(id, true);
        if (place.path != no_read && span(id, place) >= reads[id].length * 0.70) locations[id] = place;
    }
    for (u32 id : order) {
        if (locations[id].path != no_read) continue;
        if (overlaps.parents[id].target != no_read &&
            locations[overlaps.parents[id].target >> 1].path == no_read) continue;
        const auto place = place_on_path(id, false);
        if (place.path != no_read && span(id, place) >= reads[id].length * 0.75) {
            locations[id] = place;
        } else if ((!p.ont && (reads[id].length >= 5300 || daughters[id] >= 2)) ||
                   (p.ont && daughters[id] >= 2)) {
            make(id << 1);
        }
    }
    if (paths.empty() && !order.empty()) make(order.front() << 1);
    for (u32 id : order) {
        if (locations[id].path == no_read) locations[id] = place_on_path(id, false);
    }

    std::vector<uint8_t> backbone(reads.size());
    for (const auto& path : paths) for (u32 handle : path.walk) backbone[handle >> 1] = 1;
    for (u32 id = 0; id < reads.size(); ++id) {
        const auto pos = locations[id];
        if (backbone[id] || pos.path == no_read) continue;
        if (span(id, pos) >= std::min<int64_t>(1500, reads[id].length * 0.62))
            paths[pos.path].supports.push_back({pos.start, (id << 1) | pos.reverse});
    }
    return paths;
}

std::string draft_sequence(const Layout& path, const ReadStore& reads, const std::vector<Overlap>& next,
                           const std::vector<LayoutPosition>& locations) {
    std::string draft;
    draft.reserve(path.length + 100);
    u32 previous = no_read;
    for (u32 handle : path.walk) {
        const u32 id = handle >> 1;
        const auto read = reads[id];
        u32 from = 0;
        if (previous != no_read) {
            const auto stitch = next[previous];
            const int64_t cut = locations[id].start + stitch.target_anchor;
            if (cut < 0 || cut > int64_t(draft.size()) || stitch.target_anchor > read.length) break;
            draft.resize(cut);
            from = stitch.target_anchor;
        }
        read.append(draft, from, read.length, handle & 1);
        previous = handle;
    }
    if (draft.size() > path.length) draft.resize(path.length);
    return draft;
}

void discover_overlaps(const ReadStore& reads, const LongParams& p, unsigned threads, Overlaps& overlaps) {
    const EndIndex index(reads, p, threads);
    std::vector<VerifyScratch> scratch(threads);
    constexpr size_t block = 24;
    parallel(threads, (reads.size() + block - 1) / block, [&](unsigned t, size_t i) {
        for (u32 j = i * block; j < std::min((i + 1) * block, reads.size()); ++j)
            find_overlaps(j, reads, index, p, scratch[t], overlaps);
    });
}

std::pair<u64, u64> overlap_coverage(const ReadStore& reads, const Overlaps& overlaps) {
    u64 supported = 0, total = 0;
    for (size_t i = 0; i < reads.size(); ++i) {
        const auto len = reads[i].length;
        total += len;
        if (overlaps.parents[i].target != no_read || !overlaps.extensions[i * 2].empty() ||
            !overlaps.extensions[i * 2 + 1].empty()) supported += len;
    }
    return {supported, total};
}

ReadStore correct_noisy_reads(const ReadStore& reads, const Overlaps& overlaps,
                              const LongParams& p, unsigned threads) {
    struct Donor {
        LongSupport place;
        u32 span;
        unsigned score;
    };

    std::vector<std::vector<Overlap>> contained(reads.size());
    for (u32 i = 0; i < reads.size(); ++i) {
        const auto e = overlaps.parents[i];
        if (e.target != no_read)
            contained[e.target >> 1].push_back(e.inverse(i << 1, reads[i].length, reads[e.target >> 1].length));
    }

    ReadStore corrected(threads);
    constexpr size_t block = 16;
    parallel(threads, (reads.size() + block - 1) / block, [&](unsigned t, size_t i) {
        std::vector<Donor> donors;
        std::vector<LongSupport> support;
        std::string draft;
        for (u32 id = i * block; id < std::min((i + 1) * block, reads.size()); ++id) {
            const auto raw = reads[id];
            draft.clear();
            raw.append(draft, 0, raw.length, false);
            if (raw.length > 110000) {
                corrected.append(t, draft);
                continue;
            }

            donors.clear();
            auto vote = [&](Overlap e, bool reverse) {
                if (e.target == no_read || e.score < 108) return;
                const auto mate = reads[e.target >> 1];
                const int from = reverse ? int(raw.length) - int(mate.length) - e.delta() : e.delta();
                const size_t span = expected_span(raw, mate, from);
                if (span < p.min_overlap) return;
                donors.push_back({{from, e.target ^ reverse}, u32(span), e.score});
            };
            for (const auto& e : overlaps.extensions[id * 2]) vote(e, false);
            for (const auto& e : overlaps.extensions[id * 2 + 1]) vote(e, true);
            vote(overlaps.parents[id], false);
            for (const auto& e : contained[id]) vote(e, false);

            std::sort(donors.begin(), donors.end(), [](const auto& a, const auto& b) {
                return std::pair{a.score + std::min(240u, a.span / 40), a.span}
                     > std::pair{b.score + std::min(240u, b.span / 40), b.span};
            });
            support.clear();
            support.push_back({0, id << 1});
            for (const auto& d : donors) {
                if (support.size() >= 21) break;
                if (std::none_of(support.begin(), support.end(), [&](auto v) {
                        return (v.handle >> 1) == (d.place.handle >> 1);
                    })) support.push_back(d.place);
            }
            if (support.size() < 3) {
                corrected.append(t, draft);
                continue;
            }
            std::sort(support.begin(), support.end(), [](auto a, auto b) { return a.start < b.start; });
            auto polished = correct_long_read(draft, reads, support, p);
            corrected.append(t, polished.size() >= raw.length * 0.87 && polished.size() <= raw.length * 1.13
                                 ? std::string_view(polished) : std::string_view(draft));
        }
    });
    corrected.finish();
    return corrected;
}


}  // namespace

void long_assembly(const Sample& sample, Fasta& output, unsigned threads, const fs::path&) {
    LongParams p(sample.tech == "ont");
    ReadStore reads(threads);
    const auto stats = read_batches(sample, threads, false, [&](unsigned t, ReadBatch& batch) {
        for (const auto& read : batch) {
            const auto& s = read.sequence;
            if (s.size() < p.min_read || s.size() >= (u64(1) << 30)) continue;
            reads.append(t, s);
        }
    });
    reads.finish();
    std::cerr << reads.size() << " long reads retained from " << stats.reads << " input reads ("
              << stats.bases << " bases)\n";
    if (!reads.size()) return;

    Overlaps overlaps(reads.size());
    discover_overlaps(reads, p, threads, overlaps);
    if (p.ont && reads.size() >= 24) {
        const auto [supported, total] = overlap_coverage(reads, overlaps);
        if (supported * 100 < total * 68) {
            LongParams noisy(true, true);
            std::cerr << "retrying sparse nanopore overlaps with denser 13-mer seeds\n";
            Overlaps second(reads.size());
            discover_overlaps(reads, noisy, threads, second);
            if (overlap_coverage(reads, second).first > supported + std::max(total / 12, supported / 8)) {
                p = noisy;
                overlaps.extensions.swap(second.extensions);
                overlaps.parents.swap(second.parents);
            }
        }
    }
    bool symmetry_added = false;
    if (p.rough && stats.bases <= 10000000000ULL) {
        complete_edges(overlaps, reads, threads);
        symmetry_added = true;
        const auto [before, total] = overlap_coverage(reads, overlaps);
        std::cerr << "correcting noisy reads with verified overlaps before layout\n";
        auto corrected = correct_noisy_reads(reads, overlaps, p, threads);
        LongParams regular(true);
        Overlaps refined(corrected.size());
        discover_overlaps(corrected, regular, threads, refined);
        const auto [after, new_total] = overlap_coverage(corrected, refined);
        if (after * 100.0 / new_total >= before * 100.0 / total - 4.0 &&
            after * 100.0 / new_total >= 55.0) {
            reads = std::move(corrected);
            overlaps.extensions.swap(refined.extensions);
            overlaps.parents.swap(refined.parents);
            symmetry_added = false;
            p = regular;
        }
    }
    const size_t edges = std::accumulate(overlaps.extensions.begin(), overlaps.extensions.end(), size_t(0),
                                         [](size_t n, const auto& v) { return n + v.size(); });
    const size_t contained = std::count_if(overlaps.parents.begin(), overlaps.parents.end(),
                                           [](auto q) { return q.target != no_read; });
    std::cerr << edges << " directed dovetail candidates, " << contained << " contained reads\n";
    if (!symmetry_added) complete_edges(overlaps, reads, threads);
    auto next = reduce_edges(overlaps, reads, threads, p);
    const size_t extensions = extend_through_paths(next, overlaps, reads, p, threads);
    if (extensions) std::cerr << extensions << " path-consistent terminal joins\n";
    std::vector<LayoutPosition> locations(reads.size());
    auto paths = make_layouts(reads, overlaps, next, p, locations);
    std::vector<std::vector<Overlap>>().swap(overlaps.extensions);
    std::vector<Overlap>().swap(overlaps.parents);
    const size_t linked = std::count_if(paths.begin(), paths.end(), [](const auto& p) { return p.walk.size() > 1; });
    std::cerr << paths.size() << " layouts (" << linked << " with dovetails)\n";
    std::sort(paths.begin(), paths.end(), [](const auto& a, const auto& b) { return a.length > b.length; });
    std::mutex write_lock;
    parallel(threads, paths.size(), [&](unsigned, size_t i) {
        const auto& path = paths[i];
        auto draft = draft_sequence(path, reads, next, locations);
        if (draft.size() < 500) return;
        if (path.supports.size() >= 2) {
            auto& support = paths[i].supports;
            std::sort(support.begin(), support.end(), [](const auto& a, const auto& b) { return a.start < b.start; });
            std::string consensus;
            consensus.reserve(draft.size());
            constexpr size_t step = 64000, flank = 768;
            for (size_t start = 0; start < draft.size(); start += step) {
                const size_t a = start > flank ? start - flank : 0;
                const size_t b = std::min(draft.size(), start + step + flank);
                const auto tile = std::string_view(draft).substr(a, b - a);
                consensus += polish_long_tile(tile, a, start - a, std::min(draft.size(), start + step) - a,
                                              reads, support, p);
            }
            draft = std::move(consensus);
        }
        if (draft.size() >= 500) {
            const std::lock_guard<std::mutex> lock(write_lock);
            output.write(sample.name, draft);
        }
    });
}

}  // namespace es
