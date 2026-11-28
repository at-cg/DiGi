// Writes the haplotype graph as GFA. Node ids follow the IQP lattice (source and sink left out):
//   haplotype node (row, col) -> row*(r+1) + col + 1     sequence of [pos[col], pos[col+1])
//   junction node c           -> H*(r+1) + c + 1         no sequence
// Haplotype segments are tagged with haplotype name (hp) and assembly range [start, end) (rr).
//
// Usage: gfa_const <work_dir> <fasta_dir> <out.gfa> [--no-seq]

#include <fstream>
#include <iostream>
#include <string>

#include "graph_file.hpp"

static long long junctionNode(int c, int H, int r) {
    return 1LL * H * (r + 1) + c + 1;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <work_dir> <fasta_dir> <out.gfa> [--no-seq]\n";
        return 1;
    }
    const std::string work_dir = argv[1];
    const std::string fasta_dir = argv[2];
    const std::string out_path = argv[3];
    const bool write_seq = !(argc > 4 && std::string(argv[4]) == "--no-seq");

    try {
        const HaplotypeGraph g = loadGraph(work_dir, fasta_dir);
        const int H = g.H, r = g.r;

        std::ofstream out(out_path);
        if (!out.is_open()) throw std::runtime_error("Cannot write " + out_path);
        out << "H\tVN:Z:1.0\n";

        for (int row = 0; row < H; ++row) {
            const GraphHaplotype& h = g.haps[row];
            const std::string seq = write_seq ? loadHaplotypeSequence(h) : std::string();
            for (int col = 0; col <= r; ++col) {
                const long long start = h.pos[col], end = h.pos[col + 1];
                out << "S\t" << hapNode(row, col, r) << "\t";
                if (write_seq) out << seq.substr(start, end - start);
                else           out << "*\tLN:i:" << (end - start);
                out << "\thp:Z:" << h.name << "\trr:Z:" << start << "-" << end << "\n";
            }
        }

        for (int c = 0; c < r; ++c)
            out << "S\t" << junctionNode(c, H, r) << "\t*\tLN:i:0\n";

        for (int row = 0; row < H; ++row)
            for (int col = 0; col < r; ++col)
                out << "L\t" << hapNode(row, col, r) << "\t+\t" << hapNode(row, col + 1, r) << "\t+\t0M\n";

        // every row's column c -> junction c -> every row's column c+1
        for (int c = 0; c < r; ++c)
            for (int row = 0; row < H; ++row) {
                out << "L\t" << hapNode(row, c, r) << "\t+\t" << junctionNode(c, H, r) << "\t+\t0M\n";
                out << "L\t" << junctionNode(c, H, r) << "\t+\t" << hapNode(row, c + 1, r) << "\t+\t0M\n";
            }

        std::cout << "Wrote " << out_path << ": " << H * (r + 1) + r << " segments ("
                  << H << " haplotypes x " << r + 1 << " nodes + " << r << " junctions), "
                  << H * r + 2LL * H * r << " links\n";
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
