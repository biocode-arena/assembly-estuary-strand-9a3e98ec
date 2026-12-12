#include "common.hpp"

#include <dlfcn.h>

namespace es {
namespace {

struct Zlib {
    void* handle = dlopen("libz.so.1", RTLD_LOCAL | RTLD_LAZY);
    void* (*open)(const char*, const char*) = nullptr;
    int (*read)(void*, void*, unsigned) = nullptr;
    int (*close)(void*) = nullptr;
    int (*buffer)(void*, unsigned) = nullptr;

    Zlib() {
        if (!handle) return;
        open = reinterpret_cast<decltype(open)>(dlsym(handle, "gzopen"));
        read = reinterpret_cast<decltype(read)>(dlsym(handle, "gzread"));
        close = reinterpret_cast<decltype(close)>(dlsym(handle, "gzclose"));
        buffer = reinterpret_cast<decltype(buffer)>(dlsym(handle, "gzbuffer"));
        if (!open || !read || !close) open = nullptr;
    }
    ~Zlib() { if (handle) dlclose(handle); }
};

const Zlib& zlib() {
    static Zlib library;
    return library;
}

std::string quote(std::string_view s) {
    std::string result = "'";
    for (char c : s) {
        if (c == '\'') result += "'\\''";
        else result += c;
    }
    return result + "'";
}

std::vector<std::string> split(std::string_view s, char delimiter) {
    std::vector<std::string> parts;
    while (true) {
        const size_t end = s.find(delimiter);
        parts.emplace_back(s.substr(0, end));
        if (end == std::string_view::npos) break;
        s.remove_prefix(end + 1);
    }
    return parts;
}

}  // namespace

Fastq::Fastq(const fs::path& path) : path_(path.string()), buffer_(1 << 20) {
    if (path_.ends_with(".gz")) {
        if (zlib().open) {
            gz_ = zlib().open(path_.c_str(), "rb");
            if (gz_ && zlib().buffer) zlib().buffer(gz_, 1 << 19);
        } else {
            pipe_ = true;
            file_ = popen(("gzip -dc -- " + quote(path_)).c_str(), "r");
        }
    } else {
        file_ = std::fopen(path_.c_str(), "rb");
    }
    if (!gz_ && !file_) throw std::runtime_error("cannot open " + path_);
}

Fastq::~Fastq() {
    if (gz_) zlib().close(gz_);
    if (file_ && pipe_) pclose(file_);
    if (file_ && !pipe_) std::fclose(file_);
}

bool Fastq::line(std::string& s) {
    s.clear();
    while (true) {
        if (pos_ == end_) {
            if (eof_) break;
            const int n = gz_ ? zlib().read(gz_, buffer_.data(), buffer_.size())
                              : int(std::fread(buffer_.data(), 1, buffer_.size(), file_));
            if (n < 0 || (file_ && std::ferror(file_))) throw std::runtime_error("read failure in " + path_);
            pos_ = 0;
            end_ = size_t(n);
            if (!end_) {
                eof_ = true;
                if (file_ && pipe_) {
                    const int status = pclose(file_);
                    file_ = nullptr;
                    if (status != 0) throw std::runtime_error("gzip failed on " + path_);
                }
                break;
            }
        }
        const char* start = buffer_.data() + pos_;
        const char* stop = static_cast<const char*>(std::memchr(start, '\n', end_ - pos_));
        if (stop) {
            s.append(start, stop - start);
            pos_ = size_t(stop - buffer_.data()) + 1;
            if (!s.empty() && s.back() == '\r') s.pop_back();
            return true;
        }
        s.append(start, end_ - pos_);
        pos_ = end_;
    }
    if (!s.empty() && s.back() == '\r') s.pop_back();
    return !s.empty();
}

bool Fastq::read(std::string& sequence, std::string* quality) {
    do {
        if (!line(header_)) return false;
    } while (header_.empty());
    auto invalid = [&]() { return std::runtime_error("invalid FASTQ record in " + path_ + " at " + header_); };
    if (header_.front() != '@' || !line(sequence) || !line(scratch_)) throw invalid();
    while (scratch_.empty() || scratch_.front() != '+') {
        sequence += scratch_;
        if (!line(scratch_)) throw invalid();
    }
    if (quality) quality->clear();
    size_t consumed = 0;
    do {
        if (!line(scratch_)) throw invalid();
        if (quality) *quality += scratch_;
        consumed += scratch_.size();
    } while (consumed < sequence.size());
    if (consumed != sequence.size()) throw invalid();
    return true;
}

void trim_read(std::string& seq, std::string& qual) {
    size_t end = seq.size();
    while (end && (qual[end - 1] < 43 || base_code[uint8_t(seq[end - 1])] > 3)) --end;
    size_t start = 0;
    while (start < end && (qual[start] < 43 || base_code[uint8_t(seq[start])] > 3)) ++start;
    seq.resize(end);
    qual.resize(end);
    if (start) {
        seq.erase(0, start);
        qual.erase(0, start);
    }
}

std::vector<Sample> manifest(const fs::path& file) {
    std::ifstream input(file);
    if (!input) throw std::runtime_error("cannot open manifest " + file.string());
    std::string line;
    std::getline(input, line);
    if (!line.empty() && line.back() == '\r') line.pop_back();
    const auto header = split(line, '\t');
    std::array<size_t, 3> column{};
    unsigned i = 0;
    for (const std::string name : {"sample", "tech", "files"}) {
        auto found = std::find(header.begin(), header.end(), name);
        if (found == header.end()) throw std::runtime_error("missing manifest column " + name);
        column[i++] = found - header.begin();
    }
    std::vector<Sample> result;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        const auto fields = split(line, '\t');
        if (fields.size() <= *std::max_element(column.begin(), column.end()))
            throw std::runtime_error("incomplete manifest row");
        Sample sample{fields[column[0]], fields[column[1]]};
        if (sample.tech != "illumina" && sample.tech != "ont" && sample.tech != "hifi")
            throw std::runtime_error("unknown read technology " + sample.tech);
        for (const auto& entry : split(fields[column[2]], ',')) {
            if (entry.empty()) throw std::runtime_error("empty FASTQ path");
            sample.files.push_back(file.parent_path() / entry);
        }
        result.push_back(std::move(sample));
    }
    if (result.empty()) throw std::runtime_error("manifest has no samples");
    return result;
}

ReadStats read_batches(const Sample& sample, unsigned threads, bool trim,
                       const BatchConsumer& consume, bool keep_quality, bool paired) {
    if (!zlib().open && std::any_of(sample.files.begin(), sample.files.end(),
                                   [](const auto& path) { return path.extension() == ".gz"; })) {
        const unsigned decoders = paired ? 2 : 1;
        threads = threads > decoders ? threads - decoders : 1;
    }
    std::mutex lock;
    std::condition_variable ready, space;
    std::deque<ReadBatch> queue;
    bool closed = false;
    std::exception_ptr error;
    auto fail = [&]() {
        {
            std::lock_guard<std::mutex> guard(lock);
            if (!error) error = std::current_exception();
            closed = true;
        }
        ready.notify_all();
        space.notify_all();
    };
    auto worker = [&](unsigned t) {
        try {
            while (true) {
                ReadBatch batch;
                {
                    std::unique_lock<std::mutex> guard(lock);
                    ready.wait(guard, [&]() { return closed || !queue.empty(); });
                    if (queue.empty() || error) return;
                    batch = std::move(queue.front());
                    queue.pop_front();
                }
                space.notify_one();
                consume(t, batch);
            }
        } catch (...) {
            fail();
        }
    };
    std::vector<std::thread> pool;
    for (unsigned t = 0; t + 1 < threads; ++t) pool.emplace_back(worker, t);
    ReadStats stats;
    try {
        ReadBatch batch;
        size_t size = 0;
        auto send = [&]() {
            if (threads == 1) {
                consume(0, batch);
                batch.clear();
                return;
            }
            std::unique_lock<std::mutex> guard(lock);
            space.wait(guard, [&]() { return closed || queue.size() < threads * 3; });
            if (error) std::rethrow_exception(error);
            queue.emplace_back(std::move(batch));
            ready.notify_one();
        };
        auto add = [&](std::string& seq, std::string& qual, bool valid) {
            if (valid) {
                stats.bases += seq.size();
                ++stats.reads;
                if (trim) trim_read(seq, qual);
                size += seq.size() + 64 + (keep_quality ? qual.size() : 0);
                batch.push_back({std::move(seq), keep_quality ? std::move(qual) : std::string()});
            } else {
                batch.emplace_back();
            }
        };
        for (size_t i = 0; i < sample.files.size();) {
            Fastq first(sample.files[i++]);
            std::unique_ptr<Fastq> second;
            if (paired && i < sample.files.size()) second = std::make_unique<Fastq>(sample.files[i++]);
            std::string seq[2], qual[2];
            while (true) {
                const bool a = first.read(seq[0], trim || keep_quality ? &qual[0] : nullptr);
                const bool b = second && second->read(seq[1], trim || keep_quality ? &qual[1] : nullptr);
                if (!a && !b) break;
                add(seq[0], qual[0], a);
                if (paired) add(seq[1], qual[1], b);
                if (size >= (1 << 19)) {
                    send();
                    size = 0;
                }
            }
        }
        if (!batch.empty()) send();
    } catch (...) {
        fail();
    }
    {
        std::lock_guard<std::mutex> guard(lock);
        closed = true;
    }
    ready.notify_all();
    for (auto& t : pool) t.join();
    if (error) std::rethrow_exception(error);
    return stats;
}

Fasta::Fasta(const fs::path& path) : output_(path, std::ios::binary) {
    if (!output_) throw std::runtime_error("cannot create " + path.string());
    output_.exceptions(std::ios::badbit | std::ios::failbit);
}

void Fasta::write(std::string_view sample, std::string_view s) {
    output_ << ">estuary_" << ++count_ << " sample=" << sample << " length=" << s.size() << '\n';
    for (size_t i = 0; i < s.size(); i += 80) {
        output_.write(s.data() + i, std::min<size_t>(s.size() - i, 80));
        output_.put('\n');
    }
}

Scratch::Scratch() {
    std::string pattern = "./estuary-work.XXXXXX";
    char* path = mkdtemp(pattern.data());
    if (!path) throw std::runtime_error("cannot create working directory");
    path_ = path;
}

Scratch::~Scratch() {
    std::error_code ignored;
    fs::remove_all(path_, ignored);
}

}  // namespace es
