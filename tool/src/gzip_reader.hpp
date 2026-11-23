#pragma once

#include "common.hpp"
#include <stdexcept>

namespace skein {

// Fast zero-dependency RFC 1951/1952 streaming gzip/DEFLATE + plain file reader.
// Supports multi-member gzip (including BGZF), stored/fixed/dynamic blocks, and plain files.
class FastFileReader {
public:
    FastFileReader() = default;
    ~FastFileReader() { close(); }

    FastFileReader(const FastFileReader&) = delete;
    FastFileReader& operator=(const FastFileReader&) = delete;

    bool open(const std::string& path) {
        close();
        fp_ = std::fopen(path.c_str(), "rb");
        if (!fp_) return false;
        in_buf_.resize(IN_CAP + 16);
        out_buf_.resize(OUT_CAP + 32768 + 65536 + 512);
        in_pos_ = in_end_ = 0;
        out_pos_ = out_end_ = 0;
        eof_file_ = false;
        eof_stream_ = false;
        bitbuf_ = 0;
        bitcnt_ = 0;
        in_block_ = false;
        bfinal_ = false;
        block_type_ = 0;
        stored_rem_ = 0;

        refill_in();
        if (in_end_ - in_pos_ >= 2 && in_buf_[in_pos_] == 0x1f && in_buf_[in_pos_ + 1] == 0x8b) {
            is_gzip_ = true;
            if (!parse_gzip_header()) {
                close();
                return false;
            }
        } else {
            is_gzip_ = false;
        }
        return true;
    }

    void close() {
        if (fp_) {
            std::fclose(fp_);
            fp_ = nullptr;
        }
    }

    // Read a line (excluding trailing \n and \r). Returns false at EOF.
    inline bool readline(std::string& line) {
        line.clear();
        while (true) {
            if (out_pos_ == out_end_) {
                if (!fill_out()) {
                    return !line.empty();
                }
            }
            const uint8_t* start = out_buf_.data() + out_pos_;
            size_t avail = out_end_ - out_pos_;
            const void* nl = std::memchr(start, '\n', avail);
            if (nl) {
                size_t n = static_cast<const uint8_t*>(nl) - start;
                line.append(reinterpret_cast<const char*>(start), n);
                out_pos_ += n + 1;
                if (!line.empty() && line.back() == '\r') line.pop_back();
                return true;
            } else {
                line.append(reinterpret_cast<const char*>(start), avail);
                out_pos_ = out_end_;
            }
        }
    }

    // Read one 4-line FASTQ record. Returns false at EOF.
    inline bool read_fastq(FastqRead& rec) {
        while (true) {
            if (!readline(rec.name)) return false;
            if (!rec.name.empty()) break;
        }
        if (rec.name[0] == '@') {
            // Strip '@' and anything after first whitespace
            size_t sp = 1;
            while (sp < rec.name.size() && rec.name[sp] != ' ' && rec.name[sp] != '\t') ++sp;
            rec.name.assign(rec.name.data() + 1, sp - 1);
        }
        if (!readline(rec.seq)) return false;
        if (!readline(tmp_plus_)) return false;
        if (!readline(rec.qual)) return false;
        return true;
    }

private:
    static constexpr size_t IN_CAP = 1 << 18;      // 256 KB compressed input buffer
    static constexpr size_t OUT_CAP = 1 << 18;     // 256 KB decompressed output chunk
    static constexpr size_t WINDOW_SIZE = 32768;
    static constexpr int FAST_BITS = 10;
    static constexpr int FAST_MASK = (1 << FAST_BITS) - 1;

    struct HuffTable {
        // Primary entry: if (entry & SUB_FLAG) == 0 -> bits 0..15 = sym, bits 16..23 = nbits
        // If (entry & SUB_FLAG) != 0 -> bits 0..15 = sub_offset, bits 16..23 = sub_bits (len - FAST_BITS)
        static constexpr uint32_t SUB_FLAG = 1u << 31;
        uint32_t fast[1 << FAST_BITS];
        std::vector<uint32_t> sub;
        int max_bits = 0;

        bool build(const uint8_t* lens, int num_syms) {
            int bl_count[16] = {};
            max_bits = 0;
            for (int i = 0; i < num_syms; ++i) {
                if (lens[i] > 15) return false;
                if (lens[i] > 0) {
                    bl_count[lens[i]]++;
                    if (lens[i] > max_bits) max_bits = lens[i];
                }
            }
            if (max_bits == 0) {
                // Empty tree (e.g. distance tree with 0 symbols)
                std::memset(fast, 0, sizeof(fast));
                sub.clear();
                return true;
            }
            int next_code[16] = {};
            int code = 0;
            for (int bits = 1; bits <= 15; ++bits) {
                code = (code + bl_count[bits - 1]) << 1;
                next_code[bits] = code;
            }

            std::memset(fast, 0, sizeof(fast));
            sub.clear();

            // Determine needed subtable sizes for each FAST_BITS prefix
            uint8_t sub_max[1 << FAST_BITS] = {};
            std::vector<uint16_t> sym_codes(num_syms, 0);
            for (int i = 0; i < num_syms; ++i) {
                int len = lens[i];
                if (len == 0) continue;
                uint16_t c = static_cast<uint16_t>(next_code[len]++);
                uint16_t rc = bitrev16(c, len);
                sym_codes[i] = rc;
                if (len > FAST_BITS) {
                    uint32_t pref = rc & FAST_MASK;
                    uint8_t extra = static_cast<uint8_t>(len - FAST_BITS);
                    if (extra > sub_max[pref]) sub_max[pref] = extra;
                }
            }

            // Allocate subtables
            for (int p = 0; p < (1 << FAST_BITS); ++p) {
                if (sub_max[p] > 0) {
                    uint32_t off = static_cast<uint32_t>(sub.size());
                    uint32_t sz = 1u << sub_max[p];
                    sub.resize(off + sz, 0);
                    fast[p] = SUB_FLAG | (static_cast<uint32_t>(sub_max[p]) << 16) | off;
                }
            }

            // Populate primary and secondary tables
            for (int i = 0; i < num_syms; ++i) {
                int len = lens[i];
                if (len == 0) continue;
                uint16_t rc = sym_codes[i];
                uint32_t entry = static_cast<uint32_t>(i) | (static_cast<uint32_t>(len) << 16);
                if (len <= FAST_BITS) {
                    uint32_t step = 1u << len;
                    for (uint32_t idx = rc; idx < (1u << FAST_BITS); idx += step) {
                        fast[idx] = entry;
                    }
                } else {
                    uint32_t pref = rc & FAST_MASK;
                    uint32_t off = fast[pref] & 0xFFFFu;
                    uint32_t sbits = (fast[pref] >> 16) & 0xFFu;
                    uint32_t ssz = 1u << sbits;
                    uint32_t rem_len = static_cast<uint32_t>(len - FAST_BITS);
                    uint32_t step = 1u << rem_len;
                    uint32_t sub_entry = static_cast<uint32_t>(i) | (rem_len << 16);
                    for (uint32_t idx = rc >> FAST_BITS; idx < ssz; idx += step) {
                        sub[off + idx] = sub_entry;
                    }
                }
            }
            return true;
        }

        static inline uint16_t bitrev16(uint16_t v, int bits) noexcept {
            uint16_t r = 0;
            for (int i = 0; i < bits; ++i) {
                r = static_cast<uint16_t>((r << 1) | (v & 1));
                v >>= 1;
            }
            return r;
        }
    };

    inline void refill_in() {
        size_t rem = in_end_ - in_pos_;
        if (rem > 0 && in_pos_ > 0) {
            std::memmove(in_buf_.data(), in_buf_.data() + in_pos_, rem);
        }
        in_pos_ = 0;
        in_end_ = rem;
        if (!eof_file_) {
            size_t n = std::fread(in_buf_.data() + in_end_, 1, IN_CAP - in_end_, fp_);
            in_end_ += n;
            if (n == 0) eof_file_ = true;
        }
        // Zero-pad 8 bytes past in_end_ for safe unaligned 64-bit loads
        std::memset(in_buf_.data() + in_end_, 0, 8);
    }

    inline void ensure_bits(int n) {
        if (bitcnt_ < n) {
            if (in_end_ - in_pos_ < 8) {
                refill_in();
            }
            if (in_end_ - in_pos_ >= 8) {
                uint64_t w;
                std::memcpy(&w, in_buf_.data() + in_pos_, 8);
                int bytes = (63 - bitcnt_) >> 3;
                bitbuf_ |= w << bitcnt_;
                in_pos_ += static_cast<size_t>(bytes);
                bitcnt_ += bytes * 8;
            } else {
                while (bitcnt_ <= 56 && in_pos_ < in_end_) {
                    bitbuf_ |= static_cast<uint64_t>(in_buf_[in_pos_++]) << bitcnt_;
                    bitcnt_ += 8;
                }
            }
        }
    }

    inline uint32_t pull_bits(int n) {
        ensure_bits(n);
        uint32_t v = static_cast<uint32_t>(bitbuf_ & ((1ULL << n) - 1));
        bitbuf_ >>= n;
        bitcnt_ -= n;
        return v;
    }

    inline uint8_t read_byte_aligned() {
        if (bitcnt_ >= 8) {
            uint8_t b = static_cast<uint8_t>(bitbuf_ & 0xFF);
            bitbuf_ >>= 8;
            bitcnt_ -= 8;
            return b;
        }
        if (in_pos_ == in_end_) refill_in();
        if (in_pos_ == in_end_) return 0;
        return in_buf_[in_pos_++];
    }

    inline void drop_bits_to_byte() {
        int drop = bitcnt_ & 7;
        bitbuf_ >>= drop;
        bitcnt_ -= drop;
    }

    inline uint32_t decode_sym(const HuffTable& t) {
        ensure_bits(15);
        uint32_t e = t.fast[bitbuf_ & FAST_MASK];
        if (!(e & HuffTable::SUB_FLAG)) {
            int nb = static_cast<int>(e >> 16);
            bitbuf_ >>= nb;
            bitcnt_ -= nb;
            return e & 0xFFFFu;
        }
        bitbuf_ >>= FAST_BITS;
        bitcnt_ -= FAST_BITS;
        uint32_t off = e & 0xFFFFu;
        uint32_t sbits = (e >> 16) & 0xFFu;
        uint32_t se = t.sub[off + (bitbuf_ & ((1u << sbits) - 1))];
        int nb = static_cast<int>(se >> 16);
        bitbuf_ >>= nb;
        bitcnt_ -= nb;
        return se & 0xFFFFu;
    }

    bool parse_gzip_header() {
        // Put any buffered whole bytes back? At member boundary, bitcnt_ is multiple of 8
        drop_bits_to_byte();
        uint8_t id1 = read_byte_aligned();
        uint8_t id2 = read_byte_aligned();
        if (id1 != 0x1f || id2 != 0x8b) return false;
        uint8_t cm = read_byte_aligned();
        if (cm != 8) return false;
        uint8_t flg = read_byte_aligned();
        // Skip MTIME(4), XFL(1), OS(1)
        for (int i = 0; i < 6; ++i) read_byte_aligned();
        if (flg & 0x04) { // FEXTRA
            uint16_t xlen = read_byte_aligned();
            xlen |= static_cast<uint16_t>(read_byte_aligned()) << 8;
            for (uint16_t i = 0; i < xlen; ++i) read_byte_aligned();
        }
        if (flg & 0x08) { // FNAME
            while (read_byte_aligned() != 0) {}
        }
        if (flg & 0x10) { // FCOMMENT
            while (read_byte_aligned() != 0) {}
        }
        if (flg & 0x02) { // FHCRC
            read_byte_aligned();
            read_byte_aligned();
        }
        bfinal_ = false;
        in_block_ = false;
        return true;
    }

    bool start_next_block() {
        if (bfinal_) {
            // End of DEFLATE stream: skip 8-byte gzip trailer (CRC32 + ISIZE)
            drop_bits_to_byte();
            for (int i = 0; i < 8; ++i) read_byte_aligned();
            // Check if another gzip member follows (multi-member / BGZF)
            if (bitcnt_ < 16 && in_end_ - in_pos_ < 2) refill_in();
            size_t avail_bytes = (bitcnt_ >> 3) + (in_end_ - in_pos_);
            if (avail_bytes < 2) {
                eof_stream_ = true;
                return false;
            }
            if (!parse_gzip_header()) {
                eof_stream_ = true;
                return false;
            }
        }
        bfinal_ = (pull_bits(1) != 0);
        block_type_ = static_cast<int>(pull_bits(2));
        if (block_type_ == 0) {
            drop_bits_to_byte();
            uint16_t len = read_byte_aligned();
            len |= static_cast<uint16_t>(read_byte_aligned()) << 8;
            uint16_t nlen = read_byte_aligned();
            nlen |= static_cast<uint16_t>(read_byte_aligned()) << 8;
            if (static_cast<uint16_t>(len ^ nlen) != 0xFFFFu) {
                throw std::runtime_error("Corrupt gzip stored block");
            }
            stored_rem_ = len;
            in_block_ = true;
            return true;
        } else if (block_type_ == 1) {
            uint8_t ll[288];
            for (int i = 0; i <= 143; ++i) ll[i] = 8;
            for (int i = 144; i <= 255; ++i) ll[i] = 9;
            for (int i = 256; i <= 279; ++i) ll[i] = 7;
            for (int i = 280; i <= 287; ++i) ll[i] = 8;
            uint8_t dl[32];
            for (int i = 0; i < 32; ++i) dl[i] = 5;
            litlen_tbl_.build(ll, 288);
            dist_tbl_.build(dl, 32);
            in_block_ = true;
            return true;
        } else if (block_type_ == 2) {
            int hlit = static_cast<int>(pull_bits(5)) + 257;
            int hdist = static_cast<int>(pull_bits(5)) + 1;
            int hclen = static_cast<int>(pull_bits(4)) + 4;
            static constexpr uint8_t CL_ORDER[19] = {
                16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
            };
            uint8_t cl_lens[19] = {};
            for (int i = 0; i < hclen; ++i) {
                cl_lens[CL_ORDER[i]] = static_cast<uint8_t>(pull_bits(3));
            }
            HuffTable cl_tbl;
            if (!cl_tbl.build(cl_lens, 19)) {
                throw std::runtime_error("Invalid dynamic Huffman code-length tree");
            }
            uint8_t lens[320] = {};
            int total = hlit + hdist;
            int idx = 0;
            while (idx < total) {
                uint32_t sym = decode_sym(cl_tbl);
                if (sym < 16) {
                    lens[idx++] = static_cast<uint8_t>(sym);
                } else if (sym == 16) {
                    if (idx == 0) throw std::runtime_error("Invalid Huffman repeat");
                    int rep = static_cast<int>(pull_bits(2)) + 3;
                    uint8_t prev = lens[idx - 1];
                    for (int r = 0; r < rep && idx < total; ++r) lens[idx++] = prev;
                } else if (sym == 17) {
                    int rep = static_cast<int>(pull_bits(3)) + 3;
                    for (int r = 0; r < rep && idx < total; ++r) lens[idx++] = 0;
                } else if (sym == 18) {
                    int rep = static_cast<int>(pull_bits(7)) + 11;
                    for (int r = 0; r < rep && idx < total; ++r) lens[idx++] = 0;
                } else {
                    throw std::runtime_error("Invalid code length symbol");
                }
            }
            if (!litlen_tbl_.build(lens, hlit) || !dist_tbl_.build(lens + hlit, hdist)) {
                throw std::runtime_error("Invalid dynamic Huffman tree");
            }
            in_block_ = true;
            return true;
        } else {
            throw std::runtime_error("Invalid DEFLATE block type 3");
        }
    }

    bool fill_out() {
        if (!is_gzip_) {
            if (in_pos_ < in_end_) {
                size_t n = in_end_ - in_pos_;
                std::memcpy(out_buf_.data(), in_buf_.data() + in_pos_, n);
                in_pos_ = in_end_;
                out_pos_ = 0;
                out_end_ = n;
                return true;
            }
            if (eof_file_) return false;
            size_t n = std::fread(out_buf_.data(), 1, OUT_CAP, fp_);
            if (n == 0) {
                eof_file_ = true;
                return false;
            }
            out_pos_ = 0;
            out_end_ = n;
            return true;
        }

        if (eof_stream_) return false;

        // Slide 32 KB sliding window to the start of out_buf_
        size_t keep = std::min(out_end_, WINDOW_SIZE);
        if (keep > 0 && out_end_ > keep) {
            std::memmove(out_buf_.data(), out_buf_.data() + (out_end_ - keep), keep);
        }
        out_pos_ = keep;
        out_end_ = keep;
        const size_t limit = keep + OUT_CAP;

        static constexpr uint16_t LEN_BASE[29] = {
            3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31,
            35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258
        };
        static constexpr uint8_t LEN_EXTRA[29] = {
            0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2,
            3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0
        };
        static constexpr uint16_t DIST_BASE[30] = {
            1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193,
            257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577
        };
        static constexpr uint8_t DIST_EXTRA[30] = {
            0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6,
            7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13
        };

        uint8_t* dst = out_buf_.data();

        while (out_end_ < limit) {
            if (!in_block_) {
                if (!start_next_block()) break;
            }
            if (block_type_ == 0) {
                while (stored_rem_ > 0 && out_end_ < limit) {
                    if (bitcnt_ >= 8) {
                        dst[out_end_++] = read_byte_aligned();
                        --stored_rem_;
                    } else {
                        if (in_pos_ == in_end_) refill_in();
                        size_t avail = in_end_ - in_pos_;
                        if (avail == 0) { eof_stream_ = true; break; }
                        size_t take = std::min({avail, static_cast<size_t>(stored_rem_), limit - out_end_});
                        std::memcpy(dst + out_end_, in_buf_.data() + in_pos_, take);
                        in_pos_ += take;
                        out_end_ += take;
                        stored_rem_ -= static_cast<uint32_t>(take);
                    }
                }
                if (stored_rem_ == 0) in_block_ = false;
                continue;
            }

            // Huffman block hot loop
            while (out_end_ < limit) {
                // Fast bit refill inline
                if (bitcnt_ < 32) {
                    if (in_end_ - in_pos_ >= 8) {
                        uint64_t w;
                        std::memcpy(&w, in_buf_.data() + in_pos_, 8);
                        int bytes = (63 - bitcnt_) >> 3;
                        bitbuf_ |= w << bitcnt_;
                        in_pos_ += static_cast<size_t>(bytes);
                        bitcnt_ += bytes * 8;
                    } else {
                        ensure_bits(15);
                    }
                }
                uint32_t e = litlen_tbl_.fast[bitbuf_ & FAST_MASK];
                uint32_t sym;
                if (!(e & HuffTable::SUB_FLAG)) {
                    int nb = static_cast<int>(e >> 16);
                    bitbuf_ >>= nb;
                    bitcnt_ -= nb;
                    sym = e & 0xFFFFu;
                } else {
                    bitbuf_ >>= FAST_BITS;
                    bitcnt_ -= FAST_BITS;
                    uint32_t off = e & 0xFFFFu;
                    uint32_t sbits = (e >> 16) & 0xFFu;
                    uint32_t se = litlen_tbl_.sub[off + (bitbuf_ & ((1u << sbits) - 1))];
                    int nb = static_cast<int>(se >> 16);
                    bitbuf_ >>= nb;
                    bitcnt_ -= nb;
                    sym = se & 0xFFFFu;
                }

                if (sym < 256) {
                    dst[out_end_++] = static_cast<uint8_t>(sym);
                } else if (sym == 256) {
                    in_block_ = false;
                    break;
                } else {
                    uint32_t li = sym - 257;
                    if (li >= 29) throw std::runtime_error("Invalid DEFLATE length symbol");
                    uint32_t length = LEN_BASE[li];
                    int lex = LEN_EXTRA[li];
                    if (lex) length += pull_bits(lex);

                    uint32_t di = decode_sym(dist_tbl_);
                    if (di >= 30) throw std::runtime_error("Invalid DEFLATE distance symbol");
                    uint32_t dist = DIST_BASE[di];
                    int dex = DIST_EXTRA[di];
                    if (dex) dist += pull_bits(dex);

                    if (dist > out_end_) throw std::runtime_error("Invalid DEFLATE match distance");
                    uint8_t* src = dst + (out_end_ - dist);
                    uint8_t* outp = dst + out_end_;
                    if (dist >= 8) {
                        uint32_t rem = length;
                        while (rem >= 8) {
                            std::memcpy(outp, src, 8);
                            outp += 8;
                            src += 8;
                            rem -= 8;
                        }
                        while (rem--) *outp++ = *src++;
                    } else if (dist == 1) {
                        std::memset(outp, *src, length);
                    } else {
                        for (uint32_t k = 0; k < length; ++k) outp[k] = src[k];
                    }
                    out_end_ += length;
                }
            }
        }
        return out_end_ > out_pos_;
    }

    FILE* fp_ = nullptr;
    bool is_gzip_ = false;
    bool eof_file_ = false;
    bool eof_stream_ = false;

    std::vector<uint8_t> in_buf_;
    size_t in_pos_ = 0;
    size_t in_end_ = 0;

    std::vector<uint8_t> out_buf_;
    size_t out_pos_ = 0;
    size_t out_end_ = 0;

    uint64_t bitbuf_ = 0;
    int bitcnt_ = 0;

    bool in_block_ = false;
    bool bfinal_ = false;
    int block_type_ = 0;
    uint32_t stored_rem_ = 0;

    HuffTable litlen_tbl_;
    HuffTable dist_tbl_;
    std::string tmp_plus_;
};

} // namespace skein
