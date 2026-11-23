#include "common.hpp"
#include "long_read.hpp"
#include "ref_genome.hpp"
#include "short_read.hpp"

#include <filesystem>
#include <sstream>

namespace fs = std::filesystem;

static std::vector<std::string> split_char(const std::string& s, char delim) {
    std::vector<std::string> parts;
    size_t st = 0;
    while (st <= s.size()) {
        size_t pos = s.find(delim, st);
        if (pos == std::string::npos) {
            parts.push_back(s.substr(st));
            break;
        }
        parts.push_back(s.substr(st, pos - st));
        st = pos + 1;
    }
    return parts;
}

static std::string trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r' || s[a] == '\n')) ++a;
    while (b > a && (s[b - 1] == ' ' || s[b - 1] == '\t' || s[b - 1] == '\r' || s[b - 1] == '\n')) --b;
    return s.substr(a, b - a);
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: skeinmap <ref.fa> <manifest.tsv> <out.sam> <threads>\n";
        return 1;
    }

    const std::string ref_path = argv[1];
    const std::string manifest_path = argv[2];
    const std::string out_sam_path = argv[3];
    int threads = std::max(1, std::atoi(argv[4]));

    auto t0 = std::chrono::steady_clock::now();

    // Parse manifest.tsv
    std::ifstream mf(manifest_path);
    if (!mf) {
        std::cerr << "Error: cannot open manifest " << manifest_path << "\n";
        return 1;
    }
    std::string header_line, row_line;
    if (!std::getline(mf, header_line)) {
        std::cerr << "Error: empty manifest\n";
        return 1;
    }
    while (std::getline(mf, row_line)) {
        row_line = trim(row_line);
        if (!row_line.empty()) break;
    }
    if (row_line.empty()) {
        std::cerr << "Error: no data row in manifest\n";
        return 1;
    }

    auto cols = split_char(row_line, '\t');
    if (cols.size() < 3) {
        std::cerr << "Error: malformed manifest row: " << row_line << "\n";
        return 1;
    }
    std::string sample = trim(cols[0]);
    std::string tech = trim(cols[1]);
    std::string files_field = trim(cols[2]);
    // Lowercase tech
    for (char& c : tech) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));

    fs::path manifest_dir = fs::path(manifest_path).parent_path();
    auto rel_files = split_char(files_field, ',');
    std::vector<std::string> abs_files;
    for (const auto& rf : rel_files) {
        std::string f = trim(rf);
        if (f.empty()) continue;
        fs::path p(f);
        if (p.is_relative() && !manifest_dir.empty()) p = manifest_dir / p;
        abs_files.push_back(p.string());
    }

    // Load reference genome
    skein::RefGenome ref;
    if (!ref.load(ref_path)) {
        std::cerr << "Error: failed to load reference " << ref_path << "\n";
        return 1;
    }
    std::cerr << "[SkeinMap] Loaded reference: " << ref.contigs.size() << " contigs, "
              << ref.total_bases << " bp in " << skein::elapsed_sec(t0) << "s (tech=" << tech
              << ", threads=" << threads << ")\n";

    bool ok = false;
    if (tech == "illumina") {
        if (abs_files.size() < 2) {
            std::cerr << "Error: illumina manifest must list two mate files\n";
            return 1;
        }
        ok = skein::run_illumina(ref, abs_files[0], abs_files[1], out_sam_path, threads);
    } else if (tech == "ont") {
        if (abs_files.empty()) {
            std::cerr << "Error: ont manifest must list one read file\n";
            return 1;
        }
        ok = skein::run_long_reads(ref, abs_files[0], out_sam_path, false, threads);
    } else if (tech == "hifi") {
        if (abs_files.empty()) {
            std::cerr << "Error: hifi manifest must list one read file\n";
            return 1;
        }
        ok = skein::run_long_reads(ref, abs_files[0], out_sam_path, true, threads);
    } else {
        std::cerr << "Error: unsupported tech '" << tech << "'\n";
        return 1;
    }

    if (!ok) return 1;
    std::cerr << "[SkeinMap] Total wall time: " << skein::elapsed_sec(t0) << "s\n";
    return 0;
}
