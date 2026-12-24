#include <fit_sphere.hpp>
#ifdef FILTER
#include <dbscan_filter.hpp>
#endif
#include <iomanip>
#include <iostream>

int main() {
    std::cout << std::setprecision(17);
    std::size_t count;
    while (std::cin >> count) {
        std::vector<std::array<double, 3>> points(count);
        for (auto& p : points)
            if (!(std::cin >> p[0] >> p[1] >> p[2])) return 2;
        try {
#ifdef FILTER
            const auto selected = spherefit::dbscanFilter(points);
            const auto s = spherefit::fitSphere(selected);
#else
            const auto s = spherefit::fitSphere(points);
#endif
            std::cout << "OK " << s.center[0] << ' ' << s.center[1] << ' '
                      << s.center[2] << ' ' << s.radius;
#ifdef FILTER
            for (auto p : selected)
                std::cout << ' ' << p[0] << ' ' << p[1] << ' ' << p[2];
#endif
#ifdef OLD
            for (auto i : spherefit::detail::largestCluster(points))
                std::cout << ' ' << i;
#endif
            std::cout << '\n';
        } catch (const std::exception& e) {
            std::cout << "ERROR " << e.what() << '\n';
        }
    }
    return 0;
}
