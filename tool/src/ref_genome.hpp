#pragma once

#include "common.hpp"
#include "gzip_reader.hpp"

namespace skein {

struct ContigInfo {
    std::string name;
    uint32_t offset; // start index in RefGenome::seq (after leading PAD)
    uint32_t len;
};

class RefGenome {
public:
    static constexpr uint32_t PAD = 256;

    std::vector<ContigInfo> contigs;
    std::vector<uint8_t> seq; // 0=A,1=C,2=G,3=T,4=N, padded with PAD N's before/between/after contigs
    uint64_t total_bases = 0;

    bool load(const std::string& path) {
        contigs.clear();
        seq.clear();
        total_bases = 0;

        FastFileReader reader;
        if (!reader.open(path)) return false;

        // Reserve conservatively based on file size
        FILE* fp = std::fopen(path.c_str(), "rb");
        if (fp) {
            std::fseek(fp, 0, SEEK_END);
            long sz = std::ftell(fp);
            std::fclose(fp);
            if (sz > 0) seq.reserve(static_cast<size_t>(sz) + 65536);
        }

        seq.insert(seq.end(), PAD, 4);

        std::string line;
        int cur_idx = -1;
        while (reader.readline(line)) {
            if (line.empty()) continue;
            if (line[0] == '>') {
                if (cur_idx >= 0) {
                    contigs[cur_idx].len = static_cast<uint32_t>(seq.size()) - contigs[cur_idx].offset;
                    total_bases += contigs[cur_idx].len;
                    seq.insert(seq.end(), PAD, 4);
                }
                size_t sp = 1;
                while (sp < line.size() && line[sp] != ' ' && line[sp] != '\t') ++sp;
                ContigInfo ci;
                ci.name.assign(line.data() + 1, sp - 1);
                ci.offset = static_cast<uint32_t>(seq.size());
                ci.len = 0;
                contigs.push_back(std::move(ci));
                cur_idx = static_cast<int>(contigs.size()) - 1;
            } else if (cur_idx >= 0) {
                size_t old = seq.size();
                size_t n = line.size();
                seq.resize(old + n);
                uint8_t* dst = seq.data() + old;
                const char* src = line.data();
                for (size_t i = 0; i < n; ++i) {
                    dst[i] = BASE_LUT[static_cast<uint8_t>(src[i])];
                }
            }
        }
        if (cur_idx >= 0) {
            contigs[cur_idx].len = static_cast<uint32_t>(seq.size()) - contigs[cur_idx].offset;
            total_bases += contigs[cur_idx].len;
            seq.insert(seq.end(), PAD, 4);
        }
        return !contigs.empty();
    }

    // Map linear position in seq[] to contig index (-1 if inside padding/out of bounds)
    inline int pos_to_contig(uint32_t lin_pos) const noexcept {
        if (contigs.empty()) return -1;
        size_t lo = 0, hi = contigs.size();
        while (lo + 1 < hi) {
            size_t mid = (lo + hi) >> 1;
            if (contigs[mid].offset <= lin_pos) lo = mid;
            else hi = mid;
        }
        const auto& c = contigs[lo];
        if (lin_pos >= c.offset && lin_pos < c.offset + c.len) {
            return static_cast<int>(lo);
        }
        return -1;
    }

    // Find nearest contig for an estimated start position (which may be slightly before contig start)
    inline int nearest_contig(uint32_t lin_pos) const noexcept {
        if (contigs.empty()) return -1;
        size_t lo = 0, hi = contigs.size();
        while (lo + 1 < hi) {
            size_t mid = (lo + hi) >> 1;
            if (contigs[mid].offset <= lin_pos) lo = mid;
            else hi = mid;
        }
        // Check if lin_pos is in padding just before lo+1
        const auto& c = contigs[lo];
        if (lin_pos >= c.offset && lin_pos < c.offset + c.len) return static_cast<int>(lo);
        if (lo + 1 < contigs.size() && lin_pos + PAD >= contigs[lo + 1].offset &&
            lin_pos < contigs[lo + 1].offset) {
            return static_cast<int>(lo + 1);
        }
        return static_cast<int>(lo);
    }
};

} // namespace skein
