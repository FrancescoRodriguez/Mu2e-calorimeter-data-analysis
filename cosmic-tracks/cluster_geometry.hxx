#ifndef CLUSTER_GEOMETRY_HXX
#define CLUSTER_GEOMETRY_HXX

#include <cmath>
#include <cstddef>
#include <vector>

namespace cluster_geometry {
struct Line {
    double x = 0., y = 0., phi = 0.;
};

// With equal isotropic errors, the centroid is a point of the best fit line.
inline Line fit(const std::vector<double>& x, const std::vector<double>& y)
{
    Line line;
    for (std::size_t i = 0; i < x.size(); ++i) {
        line.x += x[i];
        line.y += y[i];
    }
    line.x /= x.size();
    line.y /= x.size();

// Let's define quantities useful to compute the line inclination (phi). 
    double xx = 0., xy = 0., yy = 0.;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double dx = x[i] - line.x, dy = y[i] - line.y;
        xx += dx * dx;
        xy += dx * dy;
        yy += dy * dy;
    }
    const double pi = std::acos(-1.);
    line.phi = 0.5 * std::atan2(2. * xy, xx - yy);
    if (line.phi < 0.) line.phi += pi;
    if (line.phi >= pi) line.phi = 0.; 
    return line;
}
}
#endif
