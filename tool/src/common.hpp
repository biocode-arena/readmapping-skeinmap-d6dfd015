#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <mutex>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

namespace skein {

// Base encoding: A=0, C=1, G=2, T=3, N/other=4
inline constexpr std::array<uint8_t, 256> make_base_table() {
    std::array<uint8_t, 256> t{};
    for (int i = 0; i < 256; ++i) t[i] = 4;
    t['A'] = t['a'] = 0;
    t['C'] = t['c'] = 1;
    t['G'] = t['g'] = 2;
    t['T'] = t['t'] = 3;
    return t;
}

inline constexpr std::array<uint8_t, 256> BASE_LUT = make_base_table();

inline constexpr std::array<char, 256> make_comp_ascii() {
    std::array<char, 256> t{};
    for (int i = 0; i < 256; ++i) t[i] = 'N';
    t['A'] = t['a'] = 'T';
    t['C'] = t['c'] = 'G';
    t['G'] = t['g'] = 'C';
    t['T'] = t['t'] = 'A';
    return t;
}

inline constexpr std::array<char, 256> COMP_ASCII = make_comp_ascii();
inline constexpr uint8_t COMP_2BIT[5] = {3, 2, 1, 0, 4};

// Invertible 64-bit mixing hash (SplitMix64 / Wang-style bijection)
inline uint64_t hash64(uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Fast 64-bit invertible mix preserving exact low N bits if masked, or full 64-bit bijection
inline uint64_t mix_kmer64(uint64_t key, uint64_t mask) noexcept {
    key = (~key + (key << 21)) & mask;
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8)) & mask;
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4)) & mask;
    key = key ^ (key >> 28);
    key = (key + (key << 31)) & mask;
    return key;
}

// Fast integer to string append
inline void append_u32(std::string& out, uint32_t v) {
    char buf[16];
    char* p = buf + 16;
    do {
        *--p = static_cast<char>('0' + (v % 10));
        v /= 10;
    } while (v);
    out.append(p, buf + 16 - p);
}

inline void append_i32(std::string& out, int32_t v) {
    if (v < 0) {
        out.push_back('-');
        append_u32(out, static_cast<uint32_t>(-static_cast<int64_t>(v)));
    } else {
        append_u32(out, static_cast<uint32_t>(v));
    }
}

struct CigarOp {
    uint32_t len;
    char op; // 'M', 'I', 'D', 'S', 'H'
};

inline void push_cigar(std::vector<CigarOp>& cigar, char op, uint32_t len) {
    if (len == 0) return;
    if (!cigar.empty() && cigar.back().op == op) {
        cigar.back().len += len;
    } else {
        cigar.push_back({len, op});
    }
}

inline void append_cigar(std::string& out, const std::vector<CigarOp>& cigar) {
    if (cigar.empty()) {
        out.push_back('*');
        return;
    }
    for (const auto& c : cigar) {
        if (c.len > 0) {
            append_u32(out, c.len);
            out.push_back(c.op);
        }
    }
}

inline uint32_t cigar_ref_len(const std::vector<CigarOp>& cigar) noexcept {
    uint32_t r = 0;
    for (const auto& c : cigar) {
        if (c.op == 'M' || c.op == 'D' || c.op == 'N' || c.op == '=' || c.op == 'X')
            r += c.len;
    }
    return r;
}

inline uint32_t cigar_query_len(const std::vector<CigarOp>& cigar) noexcept {
    uint32_t q = 0;
    for (const auto& c : cigar) {
        if (c.op == 'M' || c.op == 'I' || c.op == 'S' || c.op == '=' || c.op == 'X')
            q += c.len;
    }
    return q;
}

inline void encode_seq(const std::string& ascii, std::vector<uint8_t>& out) {
    out.resize(ascii.size());
    const char* src = ascii.data();
    uint8_t* dst = out.data();
    size_t n = ascii.size();
    for (size_t i = 0; i < n; ++i) {
        dst[i] = BASE_LUT[static_cast<uint8_t>(src[i])];
    }
}

inline void revcomp_2bit(const std::vector<uint8_t>& fwd, std::vector<uint8_t>& rc) {
    size_t n = fwd.size();
    rc.resize(n);
    for (size_t i = 0; i < n; ++i) {
        rc[i] = COMP_2BIT[fwd[n - 1 - i]];
    }
}

inline void append_revcomp_ascii(std::string& out, const std::string& seq) {
    size_t old = out.size();
    size_t n = seq.size();
    out.resize(old + n);
    char* dst = out.data() + old;
    const char* src = seq.data();
    for (size_t i = 0; i < n; ++i) {
        dst[i] = COMP_ASCII[static_cast<uint8_t>(src[n - 1 - i])];
    }
}

inline void append_reversed(std::string& out, const std::string& s) {
    size_t old = out.size();
    size_t n = s.size();
    out.resize(old + n);
    char* dst = out.data() + old;
    const char* src = s.data();
    for (size_t i = 0; i < n; ++i) {
        dst[i] = src[n - 1 - i];
    }
}

// Strip trailing /1 or /2 from read name for clean SAM QNAME (standard SAM)
inline std::string_view clean_qname(const std::string& name) noexcept {
    size_t n = name.size();
    if (n >= 2 && name[n - 2] == '/' && (name[n - 1] == '1' || name[n - 1] == '2')) {
        return std::string_view(name.data(), n - 2);
    }
    return std::string_view(name);
}

inline double elapsed_sec(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

struct FastqRead {
    std::string name;
    std::string seq;
    std::string qual;
};

} // namespace skein
