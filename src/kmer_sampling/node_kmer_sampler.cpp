// Samples canonical k-mers of every GFA segment (src/iqp/main.cpp --graph_kmers).
// Hash and threshold must match kmer_set_sampling.cpp, so that read and graph k-mers
// agree. Repeats are kept (the novel penalty counts occurrences).
//
// Input:  GFA with segment sequences; segments with sequence "*" and no length (the
//         junction nodes) are skipped
// Output: <segment name>\t<kmer>,<kmer>,...   in GFA order
// Usage:  node_kmer_sampler <graph.gfa> <out.tsv> [fraction=0.05] [k=31]

#include <cctype>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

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

// Value of the LN tag in the optional fields of an S line, 0 if absent
static long long segmentLength(const std::string& line, size_t from) {
    const size_t tag = line.find("\tLN:i:", from);
    return tag == std::string::npos ? 0 : std::stoll(line.substr(tag + 6));
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <graph.gfa> <out.tsv> [fraction=0.05] [k=31]\n";
        return 1;
    }
    const std::string gfa_path = argv[1];
    const std::string out_path = argv[2];

    try {
        const double fraction = argc > 3 ? std::stod(argv[3]) : 0.05;
        const int k = argc > 4 ? std::stoi(argv[4]) : 31;
        if (fraction <= 0.0 || fraction > 1.0) throw std::runtime_error("fraction must be in (0, 1]");
        if (k < 1) throw std::runtime_error("k must be positive");
        const double threshold = fraction * (static_cast<double>(0xFFFFFFFFUL) + 1.0);

        std::ifstream gfa(gfa_path);
        if (!gfa.is_open()) throw std::runtime_error("Cannot open GFA: " + gfa_path);
        std::ofstream out(out_path);
        if (!out.is_open()) throw std::runtime_error("Cannot write " + out_path);

        std::string kmer(k, 'A'), rev(k, 'A');
        std::string line;
        long long sequences = 0, nodes_written = 0, kmers_written = 0;

        while (std::getline(gfa, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.compare(0, 2, "S\t") != 0) continue;

            // S <name> <sequence> [tags]
            const size_t name_end = line.find('\t', 2);
            if (name_end == std::string::npos) throw std::runtime_error("S line without a sequence field: " + line);
            const std::string name = line.substr(2, name_end - 2);
            size_t seq_end = line.find('\t', name_end + 1);
            if (seq_end == std::string::npos) seq_end = line.size();
            std::string seq = line.substr(name_end + 1, seq_end - name_end - 1);

            if (seq == "*") {
                if (segmentLength(line, seq_end) > 0)
                    throw std::runtime_error("Segment " + name + " has no sequence; the GFA must include sequences");
                continue;
            }
            ++sequences;
            for (char& c : seq) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));

            const long long length = static_cast<long long>(seq.size());
            std::string kmers;
            long long count = 0;
            for (long long i = 0; i + k <= length; ++i) {
                bool ok = true;
                for (int j = 0; j < k; ++j) {
                    const char c = seq[i + j];
                    if (c != 'A' && c != 'C' && c != 'G' && c != 'T') { ok = false; break; }
                    kmer[j] = c;
                    rev[k - 1 - j] = complement(c);
                }
                if (!ok) continue;

                const std::string& canon = kmer < rev ? kmer : rev;
                const uint32_t hv = murmur3_32(reinterpret_cast<const uint8_t*>(canon.data()), k, 0);
                if (static_cast<double>(hv) >= threshold) continue;

                if (count++) kmers += ',';
                kmers += canon;
            }
            if (!count) continue;

            out << name << '\t' << kmers << '\n';
            ++nodes_written;
            kmers_written += count;
        }

        if (!sequences) throw std::runtime_error("No segment sequences in " + gfa_path);
        out.close();
        if (!out) throw std::runtime_error("Failed writing " + out_path);

        std::cerr << "Wrote " << out_path << ": " << kmers_written << " k-mers (k=" << k
                  << ", fraction=" << fraction << ") on " << nodes_written << " nodes\n";
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
