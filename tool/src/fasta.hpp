#pragma once
#include "alphabet.hpp"
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <stdexcept>

namespace kestrel {

struct SequenceBank {
    std::vector<char> names_buf;
    std::vector<uint64_t> name_offsets; // size n + 1 (null-terminated strings)
    std::vector<uint8_t> seqs_buf;
    std::vector<uint64_t> seq_offsets;  // size n + 1
    std::vector<uint32_t> seq_lens;
    uint32_t num_seqs = 0;

    void clear() {
        names_buf.clear();
        name_offsets.clear();
        seqs_buf.clear();
        seq_offsets.clear();
        seq_lens.clear();
        num_seqs = 0;
    }

    const char* name(uint32_t idx) const {
        return names_buf.data() + name_offsets[idx];
    }

    const uint8_t* seq(uint32_t idx) const {
        return seqs_buf.data() + seq_offsets[idx];
    }

    uint32_t len(uint32_t idx) const {
        return seq_lens[idx];
    }
};

class StreamingFastaReader {
public:
    explicit StreamingFastaReader(const std::string& path, size_t io_buf_bytes = 8 * 1024 * 1024)
        : fp_(nullptr), io_buf_(io_buf_bytes), buf_pos_(0), buf_end_(0), eof_(false), has_pending_header_(false) {
        fp_ = std::fopen(path.c_str(), "rb");
        if (!fp_) {
            throw std::runtime_error("Failed to open FASTA: " + path);
        }
    }

    ~StreamingFastaReader() {
        if (fp_) std::fclose(fp_);
    }

    StreamingFastaReader(const StreamingFastaReader&) = delete;
    StreamingFastaReader& operator=(const StreamingFastaReader&) = delete;

    void rewind() {
        std::fseek(fp_, 0, SEEK_SET);
        buf_pos_ = 0;
        buf_end_ = 0;
        eof_ = false;
        has_pending_header_ = false;
        pending_header_.clear();
    }

    // Read up to max_seqs or max_residues into bank; returns false if no sequences read.
    bool read_chunk(SequenceBank& bank, size_t max_seqs, size_t max_residues) {
        bank.clear();
        const auto& tbl = aa_table();

        auto start_seq = [&](const std::string& id) {
            bank.name_offsets.push_back(bank.names_buf.size());
            bank.names_buf.insert(bank.names_buf.end(), id.begin(), id.end());
            bank.names_buf.push_back('\0');
            bank.seq_offsets.push_back(bank.seqs_buf.size());
        };

        auto finish_seq = [&]() {
            if (bank.seq_offsets.size() > bank.seq_lens.size()) {
                uint64_t start = bank.seq_offsets.back();
                uint64_t end = bank.seqs_buf.size();
                bank.seq_lens.push_back(static_cast<uint32_t>(end - start));
                // Pad with 1 byte sentinel (UNKNOWN_AA) for safe prefetch/alignment
                bank.seqs_buf.push_back(UNKNOWN_AA);
                ++bank.num_seqs;
            }
        };

        if (has_pending_header_) {
            start_seq(pending_header_);
            has_pending_header_ = false;
        }

        std::string line;
        line.reserve(256);

        while (read_line(line)) {
            if (line.empty()) continue;
            if (line[0] == '>') {
                if (bank.seq_offsets.size() > bank.seq_lens.size()) {
                    finish_seq();
                }
                // Parse header ID: first whitespace-delimited token after '>'
                size_t p = 1;
                while (p < line.size() && (line[p] == ' ' || line[p] == '\t')) ++p;
                size_t q = p;
                while (q < line.size() && line[q] != ' ' && line[q] != '\t' && line[q] != '\r' && line[q] != '\n') ++q;
                std::string id = line.substr(p, q - p);

                if (bank.num_seqs >= max_seqs || bank.seqs_buf.size() >= max_residues) {
                    pending_header_ = std::move(id);
                    has_pending_header_ = true;
                    break;
                }
                start_seq(id);
            } else if (!bank.seq_offsets.empty()) {
                for (char c : line) {
                    if (c > ' ' && c != '*') {
                        bank.seqs_buf.push_back(tbl[static_cast<unsigned char>(c)]);
                    }
                }
            }
        }

        if (!has_pending_header_ && bank.seq_offsets.size() > bank.seq_lens.size()) {
            finish_seq();
        }

        bank.name_offsets.push_back(bank.names_buf.size());
        bank.seq_offsets.push_back(bank.seqs_buf.size());
        return bank.num_seqs > 0;
    }

private:
    FILE* fp_;
    std::vector<char> io_buf_;
    size_t buf_pos_;
    size_t buf_end_;
    bool eof_;
    bool has_pending_header_;
    std::string pending_header_;

    bool fill_buf() {
        if (eof_) return false;
        buf_pos_ = 0;
        buf_end_ = std::fread(io_buf_.data(), 1, io_buf_.size(), fp_);
        if (buf_end_ == 0) {
            eof_ = true;
            return false;
        }
        return true;
    }

    bool read_line(std::string& out) {
        out.clear();
        while (true) {
            if (buf_pos_ >= buf_end_) {
                if (!fill_buf()) {
                    return !out.empty();
                }
            }
            const char* start = io_buf_.data() + buf_pos_;
            const void* nl = std::memchr(start, '\n', buf_end_ - buf_pos_);
            if (nl) {
                size_t len = static_cast<const char*>(nl) - start;
                out.append(start, len);
                buf_pos_ += len + 1;
                if (!out.empty() && out.back() == '\r') out.pop_back();
                return true;
            } else {
                out.append(start, buf_end_ - buf_pos_);
                buf_pos_ = buf_end_;
            }
        }
    }
};

} // namespace kestrel
