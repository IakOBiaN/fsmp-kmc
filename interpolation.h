// Partial derivatives in J/mol per angstrom and per radian. The angular
// derivative is the sum of both partials: rotating the line of centres
// changes both tabulated angles by the same amount.
struct GridGradient {
    double radial;
    double angular;
};

inline double grid_mix(double a, double b, double t)
{
    return (1.0 - t) * a + t * b;
}

// At a grid plane the derivative jumps. Average the slopes of the two
// adjoining cells, allowing for roundoff in the fractional grid index.
const double knot_tolerance = 1e-10;
template<class Sample>
inline double angular_slope(int i, double fraction, double slope, Sample sample)
{
    if (fraction < knot_tolerance)
    {
        int left = (i == 0) ? ff_nang - 2 : i - 1;
        return 0.5 * (slope + (sample(left + 1) - sample(left)));
    }
    if (1.0 - fraction < knot_tolerance)
    {
        int right = (i + 1 == ff_nang - 1) ? 0 : i + 1;
        return 0.5 * (slope + (sample(right + 1) - sample(right)));
    }
    return slope;
}

// dist_n is in grid steps, ang1 and ang2 are already folded, in degrees.
// The cutoff planes contribute angle derivatives only, since their radii
// are fixed when differentiating the shifted potential.
template<class T>
inline double interpolate_grid(const T *grid, double dist_n, double ang1, double ang2, double beta,
                               GridGradient *gradient, bool fixed_radius)
{
    const int k = int(dist_n);
    const int i = int(ang1 / da), j = int(ang2 / da);
    const double t = dist_n - k, a = ang1 / da - i, b = ang2 / da - j;

    // Interpolate distance first, then the two angles, in both MC paths.
    auto node = [grid](int r, int u, int v) -> double {
        return grid[ff_index(r, u, v)];
    };
    auto at = [&](int u, int v) {
        if (fixed_radius) return node(k, u, v);
        return grid_mix(node(k, u, v), node(k + 1, u, v), t);
    };
    const double u00 = at(i, j),     u10 = at(i + 1, j);
    const double u01 = at(i, j + 1), u11 = at(i + 1, j + 1);
    const double low = grid_mix(u00, u10, a), high = grid_mix(u01, u11, a);
    const double energy = grid_mix(low, high, b);
    const double cap = E_INF / beta;
    if (energy >= cap)
    {
        if (gradient) *gradient = {0, 0};
        return cap;
    }
    if (!gradient) return energy;

    const double first = angular_slope(i, a, grid_mix(u10 - u00, u11 - u01, b),
        [&](int u) { return grid_mix(at(u, j), at(u, j + 1), b); });
    const double second = angular_slope(j, b, high - low,
        [&](int v) { return grid_mix(at(i, v), at(i + 1, v), a); });
    gradient->angular = (first + second) * (180.0 / (PI * da));
    gradient->radial = 0;
    if (!fixed_radius && k < cut_index)
    {
        auto plane = [&](int r) {
            return grid_mix(grid_mix(node(r, i, j), node(r, i + 1, j), a),
                            grid_mix(node(r, i, j + 1), node(r, i + 1, j + 1), a), b);
        };
        int lo = k, hi = k + 1;
        if (t < knot_tolerance && lo > 0) --lo;
        if (1.0 - t < knot_tolerance && hi < cut_index) ++hi;
        gradient->radial = (plane(hi) - plane(lo)) / ((hi - lo) * dr);
    }
    return energy;
}

// Dispatch once per interpolation, outside the individual grid lookups.
inline double interpolation(double dist_n, double ang1, double ang2, double beta,
                            GridGradient *gradient = nullptr, bool fixed_radius = false)
{
    if (!forcefield.values32.empty())
        return interpolate_grid(forcefield.values32.data(), dist_n, ang1, ang2, beta, gradient, fixed_radius);
    return interpolate_grid(forcefield.values64.data(), dist_n, ang1, ang2, beta, gradient, fixed_radius);
}
