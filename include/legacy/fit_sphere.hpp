#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace spherefit {

struct Sphere {
    std::array<double, 3> center;  // x, y, z in mm
    double radius;                // mm
};

namespace detail {
using Point = std::array<double, 3>;
using Row = std::array<double, 4>;
using Matrix = std::array<Row, 4>;
constexpr double lossScaleMm = 0.3;

inline Point difference(const Point& a, const Point& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline double squaredNorm(const Point& a) {
    return a[0]*a[0] + a[1]*a[1] + a[2]*a[2];
}

// DBSCAN minPts = 4 (includes the point itself). The epsilon is 2.5
// times the median distance to the third OTHER point. Equal-size clusters
// are resolved by the first core point encountered in input order.
inline std::vector<std::size_t> largestCluster(const std::vector<Point>& points) {
    const auto n = points.size();
    std::vector<double> third;
    third.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        std::array<double, 3> nearest;
        nearest.fill(std::numeric_limits<double>::infinity());
        for (std::size_t j = 0; j < n; ++j) {
            if (i == j) continue;
            double d2 = squaredNorm(difference(points[i], points[j]));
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
            if (squaredNorm(difference(points[i], points[j])) <= eps2)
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
        if (cluster.size() > largest.size()) largest = cluster;
    }
    if (largest.empty()) throw std::runtime_error("No DBSCAN cluster");
    std::sort(largest.begin(), largest.end());
    return largest;
}

inline void addEquation(Matrix& a, Row& b, const Row& row, double rhs, double weight) {
    for (int j = 0; j < 4; ++j) {
        b[j] += weight * row[j] * rhs;
        for (int k = 0; k < 4; ++k) a[j][k] += weight * row[j] * row[k];
    }
}

// Gaussian elimination with partial pivoting on a 4 x 4 normal system.
inline Row solve(Matrix a, Row b) {
    double scale = 0;
    for (int i = 0; i < 4; ++i) scale = std::max(scale, std::abs(a[i][i]));
    for (int i = 0; i < 4; ++i) {
        int pivot = i;
        for (int j = i+1; j < 4; ++j)
            if (std::abs(a[j][i]) > std::abs(a[pivot][i])) pivot = j;
        if (!(std::abs(a[pivot][i]) > 1e-14 * scale))
            throw std::runtime_error("Sphere geometry is singular or ill-conditioned");
        std::swap(a[i], a[pivot]);
        std::swap(b[i], b[pivot]);
        for (int j = i+1; j < 4; ++j) {
            const double factor = a[j][i] / a[i][i];
            for (int k = i+1; k < 4; ++k) a[j][k] -= factor * a[i][k];
            b[j] -= factor * b[i];
        }
    }
    for (int i = 3; i >= 0; --i) {
        for (int k = i+1; k < 4; ++k) b[i] -= a[i][k] * b[k];
        b[i] /= a[i][i];
    }
    return b;
}

inline Sphere initialSphere(const std::vector<Point>& local) {
    // Normalize for the algebraic initialization only. Refinement uses mm.
    double scale = 0;
    for (const auto& p : local) scale = std::max(scale, std::sqrt(squaredNorm(p)));
    if (!(scale > 0) || !std::isfinite(scale)) throw std::runtime_error("Invalid point spread");
    Matrix a{};
    Row b{};
    for (const auto& p : local) {
        Point u{p[0]/scale, p[1]/scale, p[2]/scale};
        addEquation(a, b, {2*u[0], 2*u[1], 2*u[2], 1}, squaredNorm(u), 1);
    }
    const Row x = solve(a, b);
    const Point c{x[0], x[1], x[2]};
    const double radius = scale * std::sqrt(x[3] + squaredNorm(c));
    if (!(radius > 0) || !std::isfinite(radius)) throw std::runtime_error("Invalid initial radius");
    return {{scale*c[0], scale*c[1], scale*c[2]}, radius};
}

inline double meanLoss(const std::vector<Point>& points, const Sphere& s) {
    double sum = 0;
    for (const auto& p : points) {
        const double e = std::sqrt(squaredNorm(difference(s.center, p))) - s.radius;
        sum += e * (e / (1 + std::hypot(1.0, e/lossScaleMm)));
    }
    return sum / points.size();
}

inline Sphere refine(const std::vector<Point>& local, Sphere s) {
    for (int iter = 0; iter < 400; ++iter) {
        Matrix a{};
        Row b{};
        for (const auto& p : local) {
            const Point v = difference(s.center, p);
            const double d = std::sqrt(squaredNorm(v));
            if (d == 0) throw std::runtime_error("Undefined radial direction at sphere center");
            const double e = d - s.radius;
            const double weight = 1 / std::hypot(1.0, e/lossScaleMm);
            addEquation(a, b, {v[0]/d, v[1]/d, v[2]/d, -1}, -e, weight);
        }
        const Row step = solve(a, b);
        const Point move{step[0], step[1], step[2]};
        if (std::sqrt(squaredNorm(move)) + std::abs(step[3]) < 1e-8) return s;

        const double oldLoss = meanLoss(local, s);
        bool accepted = false;
        for (double f = 1; f >= 1e-8; f *= 0.5) {
            Sphere trial = s;
            for (int k = 0; k < 3; ++k) trial.center[k] += f*move[k];
            trial.radius += f*step[3];
            if (trial.radius > 0 && meanLoss(local, trial) <= oldLoss + 1e-15) {
                s = trial;
                accepted = true;
                break;
            }
        }
        if (!accepted) throw std::runtime_error("Sphere refinement line search failed");
    }
    throw std::runtime_error("Sphere refinement did not converge");
}
} // namespace detail

// Fit one scan. Coordinates, returned center and fitted radius are all in mm.
// The target sphere must form the largest DBSCAN cluster. Its points must span
// three dimensions. Throws std::invalid_argument for invalid input and
// std::runtime_error if clustering, geometry or convergence prevents a fit.
[[nodiscard]] inline Sphere fitSphere(const std::vector<std::array<double, 3>>& points) {
    if (points.size() < 4) throw std::invalid_argument("At least four XYZ points are required");
    for (const auto& p : points)
        for (double v : p)
            if (!std::isfinite(v)) throw std::invalid_argument("Non-finite XYZ coordinate");

    const auto indices = detail::largestCluster(points);
    const auto anchor = points[indices.front()];
    detail::Point meanOffset{};
    for (auto i : indices)
        for (int k = 0; k < 3; ++k)
            meanOffset[k] += (points[i][k] - anchor[k]) / indices.size();

    std::vector<detail::Point> local;
    local.reserve(indices.size());
    for (auto i : indices)
        local.push_back(detail::difference(detail::difference(points[i], anchor), meanOffset));
    Sphere s = detail::refine(local, detail::initialSphere(local));
    for (int k = 0; k < 3; ++k) s.center[k] = anchor[k] + (meanOffset[k] + s.center[k]);
    return s;
}
} // namespace spherefit
