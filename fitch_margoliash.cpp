#include "tree.hpp"
#include <iostream>
#include <vector>
#include <string>
#include <limits>
#include <cmath>
#include <iomanip>
#include <map>
#include <sstream>
#include <algorithm>
#include <numeric>
#include <functional>

using namespace std;

struct FMTreeNode {
    string name;
    FMTreeNode* left = nullptr;
    FMTreeNode* right = nullptr;
    double branch_length_left = 0.0;
    double branch_length_right = 0.0;

    bool is_leaf() const {
        return left == nullptr && right == nullptr;
    }

    FMTreeNode() = default;
    FMTreeNode(string n) : name(n) {}
};

void traverse_distances(FMTreeNode* node, vector<pair<string, double>> path,
                        map<string, int>& label_index, vector<vector<double>>& dist_matrix, double acc_dist) {
    if (!node) return;

    if (node->is_leaf()) {
        for (int p = 0; p < path.size(); p++) {
            string other = path[p].first;
            double d = path[p].second;
            int i = label_index[node->name];
            int j = label_index[other];
            dist_matrix[i][j] = dist_matrix[j][i] = acc_dist + d;
        }
        path.emplace_back(node->name, 0.0);
    } else {
        auto path_left = path;
        path_left.emplace_back(node->left->name, node->branch_length_left);
        traverse_distances(node->left, path_left, label_index, dist_matrix, acc_dist + node->branch_length_left);

        auto path_right = path;
        path_right.emplace_back(node->right->name, node->branch_length_right);
        traverse_distances(node->right, path_right, label_index, dist_matrix, acc_dist + node->branch_length_right);
    }
}

double compute_least_squares_error(const vector<vector<double>>& D, FMTreeNode* tree, const vector<string>& labels) {
    int n = labels.size();
    vector<vector<double>> dist_matrix(n, vector<double>(n, 0.0));
    map<string, int> label_index;
    for (int i = 0; i < n; ++i)
        label_index[labels[i]] = i;

    traverse_distances(tree, {}, label_index, dist_matrix, 0.0);

    double error = 0.0;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            error += pow(D[i][j] - dist_matrix[i][j], 2);

    return error;
}

FMTreeNode* neighbor_joining_fm(vector<vector<double>> D, vector<string> labels) {
    int n = D.size();
    vector<FMTreeNode*> nodes(n);
    for (int i = 0; i < n; ++i)
        nodes[i] = new FMTreeNode(labels[i]);

    vector<int> active(n);
    iota(active.begin(), active.end(), 0);

    while (active.size() > 2) {
        int m = active.size();
        vector<double> total_d(n, 0.0);
        for (int i : active)
            for (int j : active)
                total_d[i] += D[i][j];

        vector<vector<double>> Q(n, vector<double>(n, numeric_limits<double>::infinity()));
        for (int i : active)
            for (int j : active)
                if (i < j)
                    Q[i][j] = (m - 2) * D[i][j] - total_d[i] - total_d[j];

        int min_i = -1, min_j = -1;
        double min_val = numeric_limits<double>::infinity();
        for (int i : active)
            for (int j : active)
                if (i < j && Q[i][j] < min_val) {
                    min_val = Q[i][j];
                    min_i = i;
                    min_j = j;
                }

        FMTreeNode* new_node = new FMTreeNode;
        double delta = (total_d[min_i] - total_d[min_j]) / (m - 2);
        double limb_i = 0.5 * D[min_i][min_j] + 0.5 * delta;
        double limb_j = 0.5 * D[min_i][min_j] - 0.5 * delta;

        new_node->left = nodes[min_i];
        new_node->right = nodes[min_j];
        new_node->branch_length_left = limb_i;
        new_node->branch_length_right = limb_j;

        vector<double> new_row(n, 0.0);
        for (int k : active)
            if (k != min_i && k != min_j)
                new_row[k] = 0.5 * (D[min_i][k] + D[min_j][k] - D[min_i][min_j]);

        for (int k : active)
            if (k != min_i && k != min_j)
                D[k][min_i] = D[min_i][k] = D[k][min_j] = D[min_j][k] = new_row[k];

        nodes[min_i] = new_node;
        active.erase(remove(active.begin(), active.end(), min_j), active.end());
    }

    FMTreeNode* root = new FMTreeNode;
    root->left = nodes[active[0]];
    root->right = nodes[active[1]];
    root->branch_length_left = D[active[0]][active[1]] / 2;
    root->branch_length_right = D[active[0]][active[1]] / 2;

    return root;
}

void optimize_branch_lengths_fm(FMTreeNode* tree, const vector<vector<double>>& D,
                                 const vector<string>& labels, double lr = 0.01, int iterations = 100) {
    for (int iter = 0; iter < iterations; ++iter) {
        function<void(FMTreeNode*)> update_branch = [&](FMTreeNode* node) {
            if (!node || node->is_leaf()) return;

            double orig_left = node->branch_length_left;
            double orig_right = node->branch_length_right;
            double base_error = compute_least_squares_error(D, tree, labels);

            node->branch_length_left += lr;
            if (compute_least_squares_error(D, tree, labels) > base_error)
                node->branch_length_left = orig_left;

            node->branch_length_right += lr;
            if (compute_least_squares_error(D, tree, labels) > base_error)
                node->branch_length_right = orig_right;

            update_branch(node->left);
            update_branch(node->right);
        };
        update_branch(tree);
    }
}

FMTreeNode* run_fitch_margoliash(vector<vector<double>> D, vector<string> labels, double& final_error) {
    FMTreeNode* tree = neighbor_joining_fm(D, labels);
    optimize_branch_lengths_fm(tree, D, labels);
    final_error = compute_least_squares_error(D, tree, labels);
    return tree;
}

string to_newick_fm(FMTreeNode* node) {
    if (node->is_leaf()) return node->name;
    string left = to_newick_fm(node->left);
    string right = to_newick_fm(node->right);
    ostringstream ss;
    ss << "(" << left << ":" << fixed << setprecision(6) << node->branch_length_left
       << "," << right << ":" << node->branch_length_right << ")";
    return ss.str();
}

void fitch_margoliash(std::vector<dmatrix_row>& D, Tree& tree, bool verbose) {
    int n = D.size();
    vector<vector<double>> D_mat(n, vector<double>(n, 0.0));
    vector<string> labels(n);

    for (int i = 0; i < n; ++i) {
        labels[i] = tree.tree[i + 1].name;
        for (int j = 0; j < n; ++j)
            D_mat[i][j] = D[i].distances[j];
    }

    double error;
    FMTreeNode* root = run_fitch_margoliash(D_mat, labels, error);

    string newick = to_newick_fm(root) + ";";
    tree.newick = newick;
    if (verbose)
        cout << "Fitch-Margoliash least squares error: " << error << endl;
}

void fitch_margoliash_tree(std::vector<dmatrix_row>& D, std::string output, bool verbose) {
    std::vector<std::string> names;
    for (int i = 0; i < (int)D.size(); i++)
        names.push_back(std::to_string(i));
    Tree tree(D, names);
    fitch_margoliash(D, tree, verbose);
    std::vector<std::string> to_write = {tree.newick};
    write_to_file(output, to_write);
}
