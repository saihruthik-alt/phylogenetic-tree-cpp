#include "tree.hpp"
#include <iostream>
#include <random>
#include <ctime>
#include <fstream>
#include <vector>
#include <string>

using namespace std;

void help() {
    std::cout << "\nArgument help:\n"
              << "1st argument:\n"
              << "            filename of the sequences ['.fasta'] format.\n\n"
              << "Additional arguments:\n"
              << "Algorithm selection:\n"
              << "            [-nj]    : Neighbor-Joining algorithm (default)\n"
              << "            [-fm]    : Fitch-Margoliash algorithm\n"
              << "            [-upgma] : UPGMA algorithm\n"
              << "            [-me]    : Minimum Evolution algorithm\n\n"
              << "Distance calculation methods:\n"
              << "            [-m] : Mahalanobis distance\n"
              << "            [-c] : Cosine distance\n"
              << "            (default: fractional k-mer count)\n\n"
              << "K-mer length (default 8):\n"
              << "            [-k INT]\n\n"
              << "Verbose output:\n"
              << "            [-v]\n";
}

std::vector<dmatrix_row> random_distance_matrix(int size) {
    std::vector<dmatrix_row> D(size);
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dis(0, 1);

    for (int i = 0; i < size; i++) {
        D[i].distances.resize(size);
        D[i].id = i;
        D[i].sum = 0;
        for (int j = 0; j < size; j++) {
            if (i == j) {
                D[i].distances[j] = 0;
            } else if (j > i) {
                D[i].distances[j] = dis(gen);
                D[i].sum += D[i].distances[j];
            } else {
                D[i].distances[j] = D[j].distances[i];
                D[i].sum += D[i].distances[j];
            }
        }
    }
    return D;
}

void random_newick_tree(int size, std::string algorithm, std::string output, bool verbose) {
    std::vector<dmatrix_row> D = random_distance_matrix(size);
    std::vector<std::string> names;
    for (int i = 0; i < size; i++)
        names.push_back(std::to_string(i));

    if (algorithm == "fm") fitch_margoliash_tree(D, output, verbose);
    else if (algorithm == "upgma") upgma_tree(D, output, verbose);
    else if (algorithm == "me") minimum_evolution_tree(D, output, verbose);
    else neighbor_joining_tree(D, output, verbose);
}

void fasta_to_newick(sequence& sequences, int kmer_length, std::string method,
                     std::string algorithm, std::string output, bool verbose) {
    vector<vector<float>> frequencies = count_kmer_frequencies(sequences, kmer_length);
    vector<dmatrix_row> D = distance_matrix(frequencies, sequences, kmer_length, method);

    if (verbose) {
        cout << "Number of sequences: " << sequences.seq.size() << endl;
    }

    Tree tree(sequences);

    if (algorithm == "fm") fitch_margoliash(D, tree, verbose);
    else if (algorithm == "upgma") upgma(D, tree, verbose);
    else if (algorithm == "me") minimum_evolution(D, tree, verbose);
    else neighbor_joining(D, tree, verbose);

    cout << "Generated Tree: " << tree.newick << endl;

    vector<string> to_write = {tree.newick};
    write_to_file(output, to_write);
}

int main(int argc, char** argv) {
    if (argc < 2) {
        help();
        return 1;
    }

    std::string input = argv[1];
    std::string method = "fractional";
    std::string algorithm = "nj";
    std::string output = "output.txt";
    int kmer_length = 8;
    bool verbose = false;

    // Parse all flags
    for (int i = 2; i < argc; i++) {
        std::string arg = argv[i];
        if (arg == "-m") method = "mahalanobis";
        else if (arg == "-c") method = "cosine";
        else if (arg == "-nj") algorithm = "nj";
        else if (arg == "-fm") algorithm = "fm";
        else if (arg == "-upgma") algorithm = "upgma";
        else if (arg == "-me") algorithm = "me";
        else if (arg == "-k" && i + 1 < argc) kmer_length = std::stoi(argv[++i]);
        else if (arg == "-v") verbose = true;
    }

    // Handle -random flag
    if (input == "-random" && argc > 2) {
        int size = std::stoi(argv[2]);
        random_newick_tree(size, algorithm, output, verbose);
        return 0;
    }

    // Read fasta file once
    sequence sequences = read_fasta(input);

    if (sequences.seq.empty()) {
        std::cerr << "Error: No sequences found in '" << input << "'" << std::endl;
        return 1;
    }

    // Handle -bootstrap flag
    for (int i = 2; i < argc; i++) {
        std::string arg = argv[i];
        if (arg == "-bootstrap" && i + 1 < argc) {
            int numBootstrap = std::stoi(argv[++i]);
            performBootstrapAnalysis(sequences.seq, numBootstrap, "bootstrap_sequences.fasta");

            std::vector<std::string> bootstrapTrees;
            for (int j = 0; j < numBootstrap; j++) {
                std::string treeOutput = "bootstrap_tree_" + std::to_string(j) + ".txt";
                sequence bseq = read_fasta("bootstrap_sequences.fasta");
                fasta_to_newick(bseq, kmer_length, method, algorithm, treeOutput, verbose);

                std::ifstream treeFile(treeOutput);
                if (!treeFile) {
                    std::cerr << "Error: Could not open " << treeOutput << std::endl;
                    continue;
                }
                std::string tree;
                std::getline(treeFile, tree);
                bootstrapTrees.push_back(tree);
                treeFile.close();
            }
            computeBootstrapSupport(bootstrapTrees, numBootstrap);
            return 0;
        }
    }

    // Normal run
    fasta_to_newick(sequences, kmer_length, method, algorithm, output, verbose);
    return 0;
}
