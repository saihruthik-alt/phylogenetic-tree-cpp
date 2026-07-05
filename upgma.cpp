#include "tree.hpp"
#include <iostream>
#include <limits>
#include <map>
#include <vector>

void upgma(std::vector<dmatrix_row>& D, Tree& tree, bool verbose) {
    int n = D.size();
    std::vector<int> current_to_original(n);
    std::vector<int> cluster_sizes(n, 1);

    for (int i = 0; i < n; i++)
        current_to_original[i] = i + 1;

    for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++)
            D[j].distances[i] = D[i].distances[j];

    std::map<int, float> node_heights;
    for (int i = 0; i < n; i++)
        node_heights[i + 1] = 0.0f;

    while (D.size() > 1) {
        double min_dist = std::numeric_limits<double>::max();
        int min_i = -1, min_j = -1;

        for (int i = 0; i < (int)D.size(); i++)
            for (int j = 0; j < i; j++)
                if (D[i].distances[j] < min_dist) {
                    min_dist = D[i].distances[j];
                    min_i = i;
                    min_j = j;
                }

        float new_height = min_dist / 2.0f;
        int orig_i = current_to_original[min_i];
        int orig_j = current_to_original[min_j];

        float dist_i = new_height - node_heights[orig_i];
        float dist_j = new_height - node_heights[orig_j];

        tree.joinNodes(orig_i, orig_j, dist_i, dist_j);
        int new_node_id = tree.tree.size() - 1;
        node_heights[new_node_id] = new_height;

        std::vector<dmatrix_row> new_D;
        new_D.reserve(D.size() - 1);

        int size_i = cluster_sizes[min_i];
        int size_j = cluster_sizes[min_j];

        for (int i = 0; i < (int)D.size(); i++) {
            if (i != min_i && i != min_j) {
                dmatrix_row new_row;
                new_row.id = D[i].id;
                for (int j = 0; j < (int)D.size(); j++)
                    if (j != min_i && j != min_j)
                        new_row.distances.push_back(D[i].distances[j]);
                float new_dist = (D[i].distances[min_i] * size_i + D[i].distances[min_j] * size_j) / (float)(size_i + size_j);
                new_row.distances.push_back(new_dist);
                new_D.push_back(new_row);
            }
        }

        dmatrix_row new_row;
        new_row.id = new_node_id;
        for (const auto& row : new_D)
            new_row.distances.push_back(row.distances.back());
        new_row.distances.push_back(0.0f);
        new_D.push_back(new_row);

        std::vector<int> new_original;
        std::vector<int> new_cluster_sizes;
        for (int i = 0; i < (int)D.size(); i++) {
            if (i != min_i && i != min_j) {
                new_original.push_back(current_to_original[i]);
                new_cluster_sizes.push_back(cluster_sizes[i]);
            }
        }
        new_original.push_back(new_node_id);
        new_cluster_sizes.push_back(size_i + size_j);

        current_to_original = new_original;
        cluster_sizes = new_cluster_sizes;
        D = new_D;
    }
}

void upgma_tree(std::vector<dmatrix_row>& D, std::string output, bool verbose) {
    std::vector<std::string> names;
    for (int i = 0; i < (int)D.size(); i++)
        names.push_back(std::to_string(i));
    Tree tree(D, names);
    upgma(D, tree, verbose);
    std::vector<std::string> to_write = {tree.newick};
    write_to_file(output, to_write);
}
