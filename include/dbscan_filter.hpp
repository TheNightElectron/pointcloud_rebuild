#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace spherefit {

// Optional preprocessing for a single scan. Returns the largest DBSCAN cluster
// in original input order, with exactly the input XYZ values. O(n^2) time,
// O(n) auxiliary space. The measured sphere should be the largest cluster.
// minPts = 4 including self, epsilon = 2.5 * median third-neighbor distance.
[[nodiscard]] inline std::vector<std::array<double, 3>> dbscanFilter(
    const std::vector<std::array<double, 3>>& points) {
    if (points.size() < 4) throw std::invalid_argument("At least four XYZ points are required");
    for (const auto& p : points)
        for (double v : p)
            if (!std::isfinite(v)) throw std::invalid_argument("Non-finite XYZ coordinate");

    const auto n = points.size();
    auto distanceSquared = [&](std::size_t i, std::size_t j) {
        const double dx = points[i][0] - points[j][0];
        const double dy = points[i][1] - points[j][1];
        const double dz = points[i][2] - points[j][2];
        return dx*dx + dy*dy + dz*dz;
    };

    std::vector<double> third;
    third.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        std::array<double, 3> nearest;
        nearest.fill(std::numeric_limits<double>::infinity());
        for (std::size_t j = 0; j < n; ++j) {
            if (i == j) continue;
            double d2 = distanceSquared(i, j);
            for (double& slot : nearest) {
                if (d2 < slot) std::swap(d2, slot);
            }
        }
        third.push_back(std::sqrt(nearest.back()));
    }
    std::sort(third.begin(), third.end());
    const double eps = 2.5 * (0.5*third[(n-1)/2] + 0.5*third[n/2]);
    const double eps2 = eps * eps;
    if (!(eps2 > 0) || !std::isfinite(eps2))
        throw std::runtime_error("Cannot determine a finite positive DBSCAN spacing");

    std::vector<std::size_t> neighbors, cluster, largest;
    auto findNeighbors = [&](std::size_t i) {
        neighbors.clear();
        for (std::size_t j = 0; j < n; ++j) {
            if (distanceSquared(i, j) <= eps2)
                neighbors.push_back(j);
        }
    };
    std::vector<bool> assigned(n, false);
    for (std::size_t seed = 0; seed < n; ++seed) {
        if (assigned[seed]) continue;
        findNeighbors(seed);
        if (neighbors.size() < 4) continue;
        cluster.assign(1, seed);
        assigned[seed] = true;
        for (std::size_t k = 0; k < cluster.size(); ++k) {
            if (k != 0) findNeighbors(cluster[k]);
            if (neighbors.size() < 4) continue;
            for (auto j : neighbors) {
                if (assigned[j]) continue;
                assigned[j] = true;
                cluster.push_back(j);
            }
        }
        // In a tie, use the first cluster reached in input order.
        if (cluster.size() > largest.size()) largest = cluster;
    }
    if (largest.empty()) throw std::runtime_error("No DBSCAN cluster");
    std::sort(largest.begin(), largest.end());
    std::vector<std::array<double, 3>> filtered;
    filtered.reserve(largest.size());
    for (const auto index : largest) filtered.push_back(points[index]);
    return filtered;
}

} // namespace spherefit
