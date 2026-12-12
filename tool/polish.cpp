#include "long.hpp"

#include <unordered_map>

namespace es {
namespace {

class Wavefront {
public:
    bool align(std::string_view a, std::string_view b, int maximum) {
        const int n = a.size(), m = b.size();
        const int goal = n - m;
        if (std::abs(goal) > maximum) return false;

        cells_.resize(size_t(maximum + 1) * (maximum + 1));
        int x = 0;
        while (x < n && x < m && a[x] == b[x]) ++x;
        cells_[0] = x;
        int distance = 0;
        for (; distance <= maximum; ++distance) {
            if (distance) {
                for (int diagonal = -distance; diagonal <= distance; ++diagonal) {
                    auto [start, op] = step(distance, diagonal, n, m);
                    (void)op;
                    int y = start - diagonal;
                    if (start >= 0) {
                        while (start < n && y < m && a[start] == b[y]) {
                            ++start;
                            ++y;
                        }
                    }
                    cells_[index(distance, diagonal)] = start;
                }
            }
            if (std::abs(goal) <= distance && cells_[index(distance, goal)] == n) break;
        }
        if (distance > maximum) return false;

        operations_.clear();
        int diagonal = goal;
        x = n;
        for (int d = distance; d > 0; --d) {
            const auto [start, op] = step(d, diagonal, n, m);
            operations_.insert(operations_.end(), x - start, uint8_t(0));
            operations_.push_back(op);
            x = start - (op != 2);
            diagonal += (op == 2) - (op == 1);
        }
        operations_.insert(operations_.end(), x, uint8_t(0));
        std::reverse(operations_.begin(), operations_.end());
        return true;
    }

    const std::vector<uint8_t>& ops() const { return operations_; }

    void normalize_deletions(std::string_view target, std::string_view query) {
        size_t x = 0, y = 0;
        for (size_t i = 0; i < operations_.size();) {
            const unsigned op = operations_[i];
            if (op != 1) {
                x += op == 0;
                ++y;
                ++i;
                continue;
            }
            size_t end = i + 1;
            while (end < operations_.size() && operations_[end] == 1) ++end;
            const size_t n = end - i;
            size_t shift = 0;
            while (shift < i && shift < x && shift < y && operations_[i - shift - 1] == 0 &&
                   target[x - shift - 1] == target[x + n - shift - 1] &&
                   query[y - shift - 1] == target[x - shift - 1]) ++shift;
            if (shift) std::rotate(operations_.begin() + i - shift, operations_.begin() + i, operations_.begin() + end);
            x += n;
            i = end;
        }
    }

private:
    static constexpr int missing = -999999999;
    static size_t index(int distance, int diagonal) { return size_t(distance) * distance + distance + diagonal; }

    int cell(int distance, int diagonal) const {
        return std::abs(diagonal) <= distance ? cells_[index(distance, diagonal)] : missing;
    }

    std::pair<int, uint8_t> step(int d, int diagonal, int n, int m) const {
        int best = missing;
        uint8_t op = 0;
        const auto check = [&](int x, uint8_t edit) {
            const int y = x - diagonal;
            if (x > best && x >= 0 && x <= n && y >= 0 && y <= m) {
                best = x;
                op = edit;
            }
        };
        check(cell(d - 1, diagonal) + 1, 0);
        check(cell(d - 1, diagonal - 1) + 1, 1);
        check(cell(d - 1, diagonal + 1), 2);
        return {best, op};
    }

    std::vector<int> cells_;
    std::vector<uint8_t> operations_;
};

struct AlignmentTrace {
    int first = 0;
    std::vector<int> query;

    void reset(int from, int to) {
        first = from;
        query.assign(to - from, -1);
    }

    void record(size_t target, int start, size_t n = 1) {
        for (size_t i = 0; i < n; ++i) query[target + i - first] = start + i;
    }
};

class Pileup {
public:
    explicit Pileup(std::string_view ref, bool measure_runs) : ref_(ref), votes_(ref.size()) {
        if (measure_runs) {
            for (size_t i = 0; i < ref_.size();) {
                size_t j = i + 1;
                while (j < ref_.size() && ref_[i] == ref_[j]) ++j;
                if (i && j < ref_.size() && j - i >= 2 && j - i <= 18) runs_.push_back({u32(i), unsigned(j - i)});
                i = j;
            }
        }
    }

    void base(size_t pos, unsigned c) {
        if (c < 5) votes_[pos][c] += (votes_[pos][c] != 65535);
    }

    void match(size_t pos, size_t n, AlignmentTrace* trace, int querypos) {
        for (size_t i = pos; i < pos + n; ++i) base(i, base_code[uint8_t(ref_[i])]);
        if (trace) trace->record(pos, querypos, n);
    }

    void insertion(size_t pos, std::string_view seq) {
        if (pos >= ref_.size() || seq.size() > 60) return;
        std::string s(seq);
        // Put equivalent insertions in a tandem run at a common boundary.
        while (pos && ref_[pos - 1] == s.back()) {
            std::rotate(s.rbegin(), s.rbegin() + 1, s.rend());
            --pos;
        }
        auto& choices = insertions_[pos];
        for (auto& [text, count] : choices) {
            if (s == text) {
                ++count;
                return;
            }
        }
        if (choices.size() < 10) choices.emplace_back(std::move(s), 1u);
    }

    void apply(size_t pos, std::string_view query, std::string_view target, bool ont,
               AlignmentTrace* trace, int querypos) {
        if (query.empty()) {
            if (target.size() <= 60) for (size_t i = 0; i < target.size(); ++i) base(pos + i, 4);
            return;
        }
        if (target.empty()) {
            insertion(pos, query);
            return;
        }
        if (query == target) {
            match(pos, target.size(), trace, querypos);
            return;
        }
        const int n = std::max(query.size(), target.size());
        const int limit = std::min(ont ? 120 : 69, 4 + n / (ont ? 3 : 8));
        if (n > (ont ? 520 : 1450) || !alignment_.align(target, query, limit)) return;
        if (ont) alignment_.normalize_deletions(target, query);

        size_t x = 0, y = 0;
        const auto& ops = alignment_.ops();
        for (size_t i = 0; i < ops.size();) {
            if (ops[i] == 0) {
                base(pos + x, base_code[uint8_t(query[y])]);
                if (trace) trace->record(pos + x, querypos + y);
                ++x;
                ++y;
                ++i;
            } else if (ops[i] == 1) {
                base(pos + x, 4);
                ++x;
                ++i;
            } else {
                const size_t first = y;
                do {
                    ++i;
                    ++y;
                } while (i < ops.size() && ops[i] == 2);
                insertion(pos + x, query.substr(first, y - first));
            }
        }
    }

    void measure_runs(const AlignmentTrace& trace, std::string_view r) {
        auto run = std::lower_bound(runs_.begin(), runs_.end(), trace.first + 1,
                                    [](const Run& x, int start) { return int(x.start) < start; });
        for (; run != runs_.end() && run->start + run->length < trace.first + trace.query.size(); ++run) {
            const int a = trace.query[run->start - trace.first - 1];
            const int b = trace.query[run->start - trace.first + run->length];
            if (a < 0 || b <= a || b - a > int(run->lens.size())) continue;
            if (r[a] != ref_[run->start - 1] || r[b] != ref_[run->start + run->length]) continue;
            const char letter = ref_[run->start];
            bool exact = true;
            for (int i = a + 1; i < b && exact; ++i) exact = r[i] == letter;
            if (exact) {
                auto& count = run->lens[b - a - 1];
                count += count < 65535;
            }
        }
    }

    std::string consensus(size_t first, size_t last, bool ont, std::vector<u32>* coordinates) const {
        std::string result;
        result.reserve(last - first);
        if (coordinates) coordinates->resize(votes_.size() + 1);
        auto run = std::lower_bound(runs_.begin(), runs_.end(), first,
                                    [](const Run& x, size_t start) { return x.start < start; });
        for (size_t i = first; i < last; ++i) {
            if (coordinates) (*coordinates)[i] = result.size();
            if (run != runs_.end() && run->start == i) {
                const auto& segment = *run++;
                const auto n = run_consensus(segment);
                if (n >= 0 && i + segment.length <= last) {
                    if (coordinates) {
                        for (unsigned j = 1; j < segment.length; ++j)
                            (*coordinates)[i + j] = result.size() + unsigned(n) * j / segment.length;
                    }
                    result.append(n, ref_[i]);
                    i += segment.length - 1;
                    continue;
                }
            }
            const auto& vote = votes_[i];
            const unsigned depth = std::accumulate(vote.begin(), vote.end(), 0u);
            auto insertion = insertions_.find(i);
            if (insertion != insertions_.end()) {
                auto choice = std::max_element(insertion->second.begin(), insertion->second.end(),
                                               [](const auto& a, const auto& b) { return a.second < b.second; });
                if (choice->second >= 2 && choice->second * 100 >= std::max(depth, 1u) * (ont ? 58 : 56))
                    result += choice->first;
            }
            const unsigned refbase = base_code[uint8_t(ref_[i])];
            unsigned best = std::min(refbase, 3u);
            for (unsigned b = 0; b < 5; ++b)
                if (vote[b] > vote[best]) best = b;
            if (vote[best] >= 2 && vote[best] * 100 > depth * (best == 4 ? 54 : 50)) {
                if (best < 4) result += bases[best];
            } else {
                result += ref_[i];
            }
        }
        if (coordinates) (*coordinates)[last] = result.size();
        return result;
    }

private:
    struct Run {
        u32 start;
        unsigned length;
        std::array<uint16_t, 24> lens{};
    };

    int run_consensus(const Run& r) const {
        const auto& counts = r.lens;
        const unsigned total = std::accumulate(counts.begin(), counts.end(), 0u);
        if (total < 3) return -1;
        const auto best = std::max_element(counts.begin(), counts.end()) - counts.begin();
        if (counts[best] < 3 || counts[best] * 100 < total * 59 || std::abs(int(best) - int(r.length)) > 4)
            return -1;
        const unsigned letter = base_code[uint8_t(ref_[r.start])];
        for (size_t p = r.start; p < r.start + r.length; ++p) {
            const auto& votes = votes_[p];
            for (unsigned b = 0; b < 4; ++b)
                if (b != letter && votes[b] > votes[letter] && votes[b] >= 2) return -1;
            const auto fancy = insertions_.find(p);
            if (fancy != insertions_.end()) {
                for (const auto& [sequence, votes] : fancy->second)
                    if (votes >= 2 && sequence.find_first_not_of(ref_[r.start]) != std::string::npos) return -1;
            }
        }
        return best;
    }

    std::string_view ref_;
    std::vector<std::array<uint16_t, 5>> votes_;
    std::vector<Run> runs_;
    std::unordered_map<size_t, std::vector<std::pair<std::string, unsigned>>> insertions_;
    Wavefront alignment_;
};

struct Anchor {
    int query, target;
};

void read_anchors(std::string_view query, int approximate, int target_length, unsigned k, int slop,
                  const LongParams& p, const PositionIndex& index, std::vector<Anchor>& anchors) {
    anchors.clear();
    const u32 mask = u32((u64(1) << (2 * k)) - 1);
    const int qsize = query.size();
    u32 word = 0;
    int next = 0;
    for (int i = 0; i < qsize; ++i) {
        word = ((word << 2) | base_code[uint8_t(query[i])]) & mask;
        const int q = i + 1 - k;
        if (q < next) continue;
        int expect = q + approximate, reach = slop, lower = 0;
        if (!anchors.empty()) {
            const auto last = anchors.back();
            const int gap = q - (last.query + k);
            expect = last.target + q - last.query;
            reach = std::min(slop, (p.ont ? 13 : 8) + gap / (p.ont ? 5 : 18));
            lower = last.target + k;
        }
        const int r = index.nearest(word, expect, reach, lower);
        if (r < 0 || r + int(k) > target_length || std::abs(r - q - approximate) > slop * 2) continue;
        anchors.push_back({q, r});
        next = q + k;
    }
}

void vote_read(std::string_view draft, int64_t relative, const LongSupport& support, ReadView read,
               const LongParams& p, const PositionIndex& index, unsigned k, Pileup& pile,
               std::vector<Anchor>& anchors, std::string& query, AlignmentTrace& trace) {
    const int slack = p.ont ? std::min(1500u, 130 + read.length / 44)
                            : std::min(950u, 60 + read.length / 120);
    const int64_t begin = std::max<int64_t>(0, -relative - slack);
    const int64_t end = std::min<int64_t>(read.length, int64_t(draft.size()) - relative + slack);
    if (end - begin < int(k) + 48) return;
    query.clear();
    read.append(query, begin, end, support.handle & 1);
    read_anchors(query, relative + begin, draft.size(), k, slack, p, index, anchors);
    if (anchors.size() < 4 || anchors.back().query - anchors.front().query < 70) return;
    const std::string_view q(query);
    const int tail_limit = p.ont ? 98 : 75;
    const auto first = anchors.front();
    const int left = std::min({first.query, first.target, tail_limit});
    AlignmentTrace* recording = p.ont ? &trace : nullptr;
    if (recording) {
        const auto end = std::min<int>(draft.size(), anchors.back().target + k + tail_limit);
        trace.reset(first.target - left, end);
    }
    if (left > 0) pile.apply(first.target - left, q.substr(first.query - left, left),
                             draft.substr(first.target - left, left), p.ont, recording, first.query - left);
    int last_q = first.query, last_t = first.target;
    for (const auto [qpos, tpos] : anchors) {
        if (qpos > last_q || tpos > last_t)
            pile.apply(last_t, q.substr(last_q, qpos - last_q), draft.substr(last_t, tpos - last_t),
                       p.ont, recording, last_q);
        pile.match(tpos, k, recording, qpos);
        last_q = qpos + k;
        last_t = tpos + k;
    }
    const size_t right = std::min({q.size() - last_q, draft.size() - last_t, size_t(tail_limit)});
    if (right) pile.apply(last_t, q.substr(last_q, right), draft.substr(last_t, right), p.ont, recording, last_q);
    if (recording) pile.measure_runs(trace, q);
}

std::string polish_pass(std::string_view draft, int64_t start, size_t first, size_t last,
                        const ReadStore& reads, const std::vector<LongSupport>& support,
                        const LongParams& p, const std::vector<u32>* old, std::vector<u32>* coordinates) {
    const unsigned k = p.rough ? 11 : p.ont ? 13 : 16;
    const unsigned stride = p.ont ? 3 : 5;
    const u32 mask = u32((u64(1) << (2 * k)) - 1);
    PositionIndex index;
    index.reset(draft.size() / stride + 1);
    u32 word = 0;
    for (size_t pos = 0; pos < draft.size(); ++pos) {
        word = ((word << 2) | base_code[uint8_t(draft[pos])]) & mask;
        if (pos + 1 >= k && (pos + 1 - k) % stride == 0) index.add(word, pos + 1 - k);
    }
    Pileup pile(draft, p.ont);
    std::vector<Anchor> anchors;
    std::string query;
    AlignmentTrace trace;
    for (const auto& place : support) {
        auto relative = place.start - start;
        if (old) {
            const size_t i = std::clamp<int64_t>(relative, 0, old->size() - 1);
            relative += int64_t((*old)[i]) - int64_t(i);
        }
        if (relative >= int64_t(draft.size()) + 1600) break;
        const auto read = reads[place.handle >> 1];
        if (relative + read.length <= -1600) continue;
        vote_read(draft, relative, place, read, p, index, k, pile, anchors, query, trace);
    }
    return pile.consensus(first, last, p.ont, coordinates);
}

}  // namespace

std::string polish_long_tile(std::string_view draft, int64_t start, size_t first, size_t last,
                             const ReadStore& reads, const std::vector<LongSupport>& support,
                             const LongParams& p) {
    if (!p.ont || support.size() < 3)
        return polish_pass(draft, start, first, last, reads, support, p, nullptr, nullptr);
    std::vector<u32> projection;
    const auto intermediate = polish_pass(draft, start, 0, draft.size(), reads, support, p, nullptr, &projection);
    if (intermediate == draft) return intermediate.substr(first, last - first);
    return polish_pass(intermediate, start, projection[first], projection[last],
                       reads, support, p, &projection, nullptr);
}

std::string correct_long_read(std::string_view draft, const ReadStore& reads,
                              const std::vector<LongSupport>& support, const LongParams& p) {
    return polish_pass(draft, 0, 0, draft.size(), reads, support, p, nullptr, nullptr);
}

}  // namespace es
