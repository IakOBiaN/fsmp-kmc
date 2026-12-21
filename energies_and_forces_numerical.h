inline double folded_angle(double angle)
{
    angle = fmod(angle, ff_fold_deg);
    if (angle < 0) angle += ff_fold_deg;
    // Roundoff at the upper endpoint must not put the next node off the grid.
    return (angle >= ff_fold_deg || angle / da >= ff_nang - 1) ? 0.0 : angle;
}

// Add the diagonal virial for this periodic image when requested. The
// damping coefficients are held fixed for the intermolecular derivative.
// The field gradients enter pressure_change_over_interface separately.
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
    GridGradient local, at_cut, before_cut;
    const double cut = interpolation(cut_index, a, b, beta, virial ? &at_cut : nullptr, true);
    const double prior = interpolation(cut_index - 1, a, b, beta, virial ? &before_cut : nullptr, true);
    const double raw = interpolation((r - min_dist) / dr, a, b, beta, virial ? &local : nullptr);
    const double shifted = raw - cut + (cut - prior) * (max_dist - r) / dr;
    en = shifted * molA.damping_coeff * molB.damping_coeff;

    if (virial)
    {
        // Both the cutoff energy and its radial slope depend on orientation.
        const double radial = local.radial - (cut - prior) / dr;
        const double angular = local.angular - at_cut.angular
                             + (at_cut.angular - before_cut.angular) * (max_dist - r) / dr;
        // W_ii = -r_i dU/dr_i. Both angles are phi - atan2(y,x), so
        // their terms cancel in the trace but have opposite signs in X and Y.
        const double cross = x * y * angular / (r * r);
        const double damping = molA.damping_coeff * molB.damping_coeff;
        virial->p_X -= damping * (x * x * radial / r + cross);
        virial->p_Y -= damping * (y * y * radial / r - cross);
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

int check_HC(const state &molA, const state &molB, double &Lx, double &Ly)
{
  if ((molA.damping_coeff == 0) || (molB.damping_coeff == 0))
  {
    return 0;
  }
	double r2;	// Distance sqaured
	double dist_x, dist_y;	// Distance between A and B molecules along x and y axies
	double dist_x_2, dist_y_2;


//		double r0 = 7.5877; // Hard core radius in A
	state molB_clone = molB;

	for (int id = -1; id < 2; id++)
	{
     if (HC_radius) {break;}
		 dist_x = 0;
		 dist_y = 0;
		 molB_clone.x = molB.x + id*Lx;
		 dist_x = molB_clone.x - molA.x;
		 dist_x_2 = dist_x*dist_x;
		 if (dist_x_2 > max_dist_2) {continue;}
		 for (int jd = -1; jd < 2; jd++)
		 {
				molB_clone.y = molB.y + jd*Ly;
				dist_y = molB_clone.y - molA.y;
				dist_y_2 = dist_y*dist_y;
				if (dist_y_2 > max_dist_2) {continue;}
				r2 = dist_x_2 + dist_y_2;
				if (r2 <= min_dist_2)
				{
					HC_radius = true;
					break;
				}
		 }
	}
  return 0;
}
