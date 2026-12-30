double switch_start, inverse_switch_width;

// Set once after loading the radial grid. The cutoff radius itself is unchanged.
void configure_cutoff()
{
    if (shifted_force) return;
    const double width = (max_dist - min_dist) * (switch_percent / 100.0);
    switch_start = max_dist - width;
    if (!(switch_start < max_dist) || !isfinite(1.0 / width))
    {
        cerr << "ERROR: switch_percent is too small for this radial grid" << endl;
        exit(1);
    }
    inverse_switch_width = 1.0 / width;
}

inline double folded_angle(double angle)
{
    if (abs(angle) >= ff_fold_deg) angle = fmod(angle, ff_fold_deg);
    if (angle < 0) angle += ff_fold_deg;
    // Roundoff at the upper endpoint must not put the next node off the grid.
    return (angle >= ff_fold_deg || angle / da >= ff_nang - 1) ? 0.0 : angle;
}

// Add the diagonal virial for this periodic image when requested. The
// damping coefficients are held fixed for the intermolecular derivative.
// The field gradients enter the interface pressure separately.
inline void energy_calculation(const state &molA, const state &molB, double & /*Lx*/, double & /*Ly*/,
                               double &beta, double &r, double x, double y, double &en,
                               results *virial = nullptr)
{
    if (r <= min_dist)
    {
        en = (E_INF / beta) * molA.damping_coeff * molB.damping_coeff;
        return;
    }
    if (r >= max_dist)
    {
        en = 0;
        return;
    }

    const double direction = atan2(y, x) * (180.0 / PI);
    const double a = folded_angle(molA.phi - direction);
    const double b = folded_angle(molB.phi - direction);
    GridGradient local;
    const double raw = interpolation((r - min_dist) / dr, a, b, beta, virial ? &local : nullptr);
    double energy = raw;
    if (shifted_force)
    {
        GridGradient at_cut, before_cut;
        const double cut = interpolation(cut_index, a, b, beta, virial ? &at_cut : nullptr, true);
        const double prior = interpolation(cut_index - 1, a, b, beta, virial ? &before_cut : nullptr, true);
        energy = raw - cut + (cut - prior) * (max_dist - r) / dr;
        if (virial)
        {
            local.radial -= (cut - prior) / dr;
            local.angular = local.angular - at_cut.angular
                          + (at_cut.angular - before_cut.angular) * (max_dist - r) / dr;
        }
    }
    else if (r > switch_start)
    {
        // Measure from the cutoff to avoid cancellation as S approaches zero.
        const double t = (max_dist - r) * inverse_switch_width;
        const double s = t*t*t * (10.0 + t * (6.0*t - 15.0));
        energy = raw * s;
        if (virial)
        {
            const double ds = -30.0 * t*t * (1.0-t)*(1.0-t) * inverse_switch_width;
            local.radial = s * local.radial + raw * ds;
            local.angular *= s;
        }
    }
    en = energy * molA.damping_coeff * molB.damping_coeff;

    if (virial)
    {
        // W_ii = -r_i dU/dr_i. Both angles are phi - atan2(y,x), so
        // their terms cancel in the trace but have opposite signs in X and Y.
        const double cross = x * y * local.angular / (r * r);
        const double damping = molA.damping_coeff * molB.damping_coeff;
        virial->p_X -= damping * (x * x * local.radial / r + cross);
        virial->p_Y -= damping * (y * y * local.radial / r - cross);
    }
}

results energies_and_forces(const state &molA, const state &molB, double &Lx, double &Ly, double &beta, bool pressure_calc)
{
    results total;
    if (molA.damping_coeff == 0 || molB.damping_coeff == 0) return total;

    for (int id = -1; id <= 1 && !HC_radius; ++id)
    {
        const double x = molB.x + id * Lx - molA.x;
        if (x * x > max_dist_2) continue;
        for (int jd = -1; jd <= 1; ++jd)
        {
            const double y = molB.y + jd * Ly - molA.y;
            const double r2 = x * x + y * y;
            if (r2 <= min_dist_2)
            {
                HC_radius = true;
                break;
            }
            if (r2 > max_dist_2) continue;
            double r = sqrt(r2), energy;
            energy_calculation(molA, molB, Lx, Ly, beta, r, x, y, energy,
                               pressure_calc ? &total : nullptr);
            total.energy += energy;
        }
    }
    if (HC_radius || total.energy >= E_INF / beta)
    {
        total.energy = E_INF / beta;
        total.p_X = total.p_Y = 0;
    }
    return total;
}

// For an overlap only the shortest distance matters, even in a small cell.
inline double nearest_distance(double a, double b, double length)
{
    return min(abs(b - a), min(abs(b - length - a), abs(b + length - a)));
}

int check_HC(const state &a, const state &b, double &Lx, double &Ly)
{
    if (HC_radius || a.damping_coeff == 0 || b.damping_coeff == 0) return 0;
    const double x = nearest_distance(a.x, b.x, Lx);
    const double y = nearest_distance(a.y, b.y, Ly);
    HC_radius = x*x + y*y <= min_dist_2;
    return 0;
}
