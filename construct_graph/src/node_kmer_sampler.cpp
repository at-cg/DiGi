// Samples canonical k-mers of every haplotype node (src/iqp/main.cpp --graph_kmers).
// Hash and threshold must match src/kmer_sampling/kmer_set_sampling.cpp, so that read
// and graph k-mers agree. Repeats are kept (the novel penalty counts occurrences).
//
// Output: <node_id>\t<kmer>,<kmer>,...   node ids as in gfa_const.cpp
// Usage:  node_kmer_sampler <work_dir> <fasta_dir> <out.tsv> [fraction=0.05] [k=31]

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>

#include "graph_file.hpp"

// MurmurHash3 by Austin Appleby (public domain): https://github.com/aappleby/smhasher
static inline uint32_t rotl32(uint32_t x, int8_t r) { return (x << r) | (x >> (32 - r)); }

static inline uint32_t fmix32(uint32_t h) {
    h ^= h >> 16;
    h *= 0x85ebca6b;
    h ^= h >> 13;
    h *= 0xc2b2ae35;
    h ^= h >> 16;
    return h;
}

static uint32_t murmur3_32(const uint8_t* key, size_t len, uint32_t seed) {
    const uint32_t c1 = 0xcc9e2d51, c2 = 0x1b873593, n = 0xe6546b64;
    uint32_t hash = seed;
    const size_t nblocks = len / 4;

    for (size_t i = 0; i < nblocks; ++i) {
        uint32_t k;
        std::memcpy(&k, key + i * 4, sizeof(uint32_t));
        k *= c1;
        k = rotl32(k, 15);
        k *= c2;
        hash ^= k;
        hash = rotl32(hash, 13);
        hash = hash * 5 + n;
    }

    const uint8_t* tail = key + nblocks * 4;
    uint32_t k1 = 0;
    switch (len & 3) {
        case 3: k1 ^= tail[2] << 16; [[fallthrough]];
        case 2: k1 ^= tail[1] << 8;  [[fallthrough]];
        case 1: k1 ^= tail[0];
                k1 *= c1;
                k1 = rotl32(k1, 15);
                k1 *= c2;
                hash ^= k1;
    }
    hash ^= static_cast<uint32_t>(len);
    return fmix32(hash);
}

static char complement(char c) {
    switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        default:  return 'A';
    }
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <work_dir> <fasta_dir> <out.tsv> [fraction=0.05] [k=31]\n";
        return 1;
    }
    const std::string work_dir = argv[1];
    const std::string fasta_dir = argv[2];
    const std::string out_path = argv[3];

    try {
        const double fraction = argc > 4 ? std::stod(argv[4]) : 0.05;
        const int k = argc > 5 ? std::stoi(argv[5]) : 31;
        if (fraction <= 0.0 || fraction > 1.0) throw std::runtime_error("fraction must be in (0, 1]");
        if (k < 1) throw std::runtime_error("k must be positive");
        const double threshold = fraction * (static_cast<double>(0xFFFFFFFFUL) + 1.0);

        const HaplotypeGraph g = loadGraph(work_dir, fasta_dir);
        std::ofstream out(out_path);
        if (!out.is_open()) throw std::runtime_error("Cannot write " + out_path);

        std::string kmer(k, 'A'), rev(k, 'A');
        long long nodes_written = 0, kmers_written = 0;

        for (int row = 0; row < g.H; ++row) {
            const GraphHaplotype& h = g.haps[row];
            std::string asm_seq = loadHaplotypeSequence(h);
            for (char& c : asm_seq) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));

            for (int col = 0; col <= g.r; ++col) {
                const long long start = h.pos[col], end = h.pos[col + 1];
                if (end - start < k) continue;

                std::string line;
                long long count = 0;
                for (long long i = start; i + k <= end; ++i) {
                    bool ok = true;
                    for (int j = 0; j < k; ++j) {
                        const char c = asm_seq[i + j];
                        if (c != 'A' && c != 'C' && c != 'G' && c != 'T') { ok = false; break; }
                        kmer[j] = c;
                        rev[k - 1 - j] = complement(c);
                    }
                    if (!ok) continue;

                    const std::string& canon = kmer < rev ? kmer : rev;
                    const uint32_t hv = murmur3_32(reinterpret_cast<const uint8_t*>(canon.data()), k, 0);
                    if (static_cast<double>(hv) >= threshold) continue;

                    if (count++) line += ',';
                    line += canon;
                }
                if (!count) continue;

                out << hapNode(row, col, g.r) << '\t' << line << '\n';
                ++nodes_written;
                kmers_written += count;
            }
        }

        std::cerr << "Wrote " << out_path << ": " << kmers_written << " k-mers (k=" << k
                  << ", fraction=" << fraction << ") on " << nodes_written << " nodes\n";
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
