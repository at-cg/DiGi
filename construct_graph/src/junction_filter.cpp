// Keeps the junctions that every haplotype can share and writes each haplotype's junction BED.
//   1. drop junctions without exactly one clean CrossMap row on every haplotype
//   2. of the rest, keep the longest chain that is in reference order on every haplotype
//      (DP, O(haplotypes * junctions^2))
//
// Usage: junction_filter <work_dir> <fasta_dir>

#include <sys/stat.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

#include "graph_file.hpp"

static std::vector<std::string> splitTabs(const std::string& line) {
    std::vector<std::string> cols;
    size_t start = 0;
    while (true) {
        size_t tab = line.find('\t', start);
        if (tab == std::string::npos) {
            cols.push_back(line.substr(start));
            return cols;
        }
        cols.push_back(line.substr(start, tab - start));
        start = tab + 1;
    }
}

struct HapLift {
    std::vector<int> clean_rows;       // clean rows per junction (we want exactly 1)
    std::vector<long long> pos;        // position of the clean row (column 7)
    std::vector<std::string> row;      // the clean row itself
};

static HapLift readLift(const std::string& raw_bed, const std::string& contig, long long length,
                        const std::unordered_map<std::string, int>& junction_index) {
    const size_t m = junction_index.size();
    HapLift lift{std::vector<int>(m, 0), std::vector<long long>(m, 0), std::vector<std::string>(m)};

    std::ifstream fin(raw_bed);
    if (!fin.is_open()) throw std::runtime_error("Cannot open CrossMap output: " + raw_bed);
    std::string line;
    while (std::getline(fin, line)) {
        std::vector<std::string> c = splitTabs(line);
        if (c.size() != 10 || c[4] != "->" || c[9] != "map_ratio=1.0000") continue;
        if (c[5] != contig && c[5] != "chr" + contig) continue;
        long long p = std::stoll(c[6]);
        if (p <= 0 || p >= length) continue;

        auto it = junction_index.find(c[3]);
        if (it == junction_index.end()) continue;
        int j = it->second;
        lift.clean_rows[j] += 1;
        lift.pos[j] = p;
        lift.row[j] = line;
    }
    return lift;
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " <work_dir> <fasta_dir>\n";
        return 1;
    }
    const std::string out = argv[1];
    const std::string fasta_dir = argv[2];

    try {
        std::vector<std::string> junctions;
        std::unordered_map<std::string, int> junction_index;
        {
            std::ifstream fin(out + "/junctions_ref.bed");
            if (!fin.is_open()) throw std::runtime_error("Cannot open " + out + "/junctions_ref.bed");
            std::string line;
            while (std::getline(fin, line)) {
                if (line.empty()) continue;
                std::vector<std::string> c = splitTabs(line);
                if (c.size() < 4) throw std::runtime_error("Fewer than 4 columns in junctions_ref.bed");
                junction_index[c[3]] = static_cast<int>(junctions.size());
                junctions.push_back(c[3]);
            }
        }
        const int total = static_cast<int>(junctions.size());

        std::vector<std::string> haps = listHaplotypes(fasta_dir);
        const int n = static_cast<int>(haps.size());
        std::vector<HapLift> lifts;
        for (const std::string& hap : haps) {
            std::string contig, seq;
            readFirstSequence(fasta_dir + "/" + hap + ".fa", contig, seq);
            std::string raw = out + "/liftover/" + hap + "/" + hap + "_junctions_raw.bed";
            lifts.push_back(readLift(raw, contig, static_cast<long long>(seq.size()), junction_index));
        }

        std::ofstream fails(out + "/lift_fails.txt");
        std::vector<int> lifted;
        for (int j = 0; j < total; ++j) {
            bool ok = true;
            for (int k = 0; k < n; ++k) {
                if (lifts[k].clean_rows[j] != 1) {
                    fails << junctions[j] << '\t' << haps[k] << '\n';
                    ok = false;
                }
            }
            if (ok) lifted.push_back(j);
        }

        // Longest chain that keeps the reference order on every haplotype
        const int m = static_cast<int>(lifted.size());
        std::vector<std::vector<long long>> pos(n, std::vector<long long>(m));
        for (int k = 0; k < n; ++k)
            for (int a = 0; a < m; ++a) pos[k][a] = lifts[k].pos[lifted[a]];

        std::vector<int> dp(m, 1), prev(m, -1);
        for (int j = 0; j < m; ++j) {
            for (int i = 0; i < j; ++i) {
                if (dp[i] + 1 <= dp[j]) continue;
                bool before_everywhere = true;
                for (int k = 0; k < n; ++k) {
                    if (pos[k][i] >= pos[k][j]) {
                        before_everywhere = false;
                        break;
                    }
                }
                if (before_everywhere) {
                    dp[j] = dp[i] + 1;
                    prev[j] = i;
                }
            }
        }

        std::vector<bool> in_chain(m, false);
        if (m > 0) {
            int last = static_cast<int>(std::max_element(dp.begin(), dp.end()) - dp.begin());
            for (int a = last; a != -1; a = prev[a]) in_chain[a] = true;
        }

        std::ofstream drops(out + "/order_drops.txt");
        std::vector<int> kept;
        for (int a = 0; a < m; ++a) {
            if (in_chain[a]) kept.push_back(lifted[a]);
            else drops << junctions[lifted[a]] << '\n';
        }

        mkdir((out + "/bed").c_str(), 0755);
        for (int k = 0; k < n; ++k) {
            std::string dir = out + "/bed/" + haps[k];
            mkdir(dir.c_str(), 0755);
            std::ofstream bed(dir + "/" + haps[k] + "_junctions.bed");
            if (!bed.is_open()) throw std::runtime_error("Cannot write " + dir + "/" + haps[k] + "_junctions.bed");
            for (int j : kept) bed << lifts[k].row[j] << '\n';
        }

        const int r = static_cast<int>(kept.size());
        std::cout << total << " junctions, " << (total - m) << " fail to lift in >=1 of " << n
                  << " haplotypes, " << (m - r) << " out of order, " << r << " kept (r = " << r << ", "
                  << (r + 1) << " nodes per haplotype)\n";
    } catch (const std::exception& e) {
        std::cerr << "junction_filter: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
