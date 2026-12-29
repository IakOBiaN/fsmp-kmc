// Cheap exclusion for the elongated cell. Match the X projections and
// strict cutoff in energies_and_forces, including both periodic images.
inline bool skip_metropolis_pair(const state &a, const state &b, double lx)
{
    if (a.damping_coeff == 0 || b.damping_coeff == 0) return true;
    const double dx = b.x - a.x;
    const double left = b.x - lx - a.x, right = b.x + lx - a.x;
    return dx*dx > max_dist_2 && left*left > max_dist_2 && right*right > max_dist_2;
}

static bool accept_metropolis_trial(const vector<state> &coordinates, const NeighborGrid &neighbors, int trial,
                                    const state &candidate, double &lx, double &ly, double &beta)
{
    // Overlap and the running energy cap reject a trial without needing
    // the old energy or consuming a random number.
    HC_radius = false;
    double new_energy = 0;
    for (int l : neighbors.query(candidate))
    {
        if (l == trial || skip_metropolis_pair(coordinates[l], candidate, lx)) continue;
        new_energy += energies_and_forces(coordinates[l], candidate, lx, ly, beta, false).energy;
        if (HC_radius || new_energy >= E_INF / beta)
        {
            HC_radius = false;
            return false;
        }
    }

    // A tabulated pair can differ slightly under exchange. Preserve the
    // original argument order and sum instead of using the stored energy.
    const state &current = coordinates[trial];
    double old_energy = 0;
    for (int l : neighbors.query(current))
    {
        if (l == trial || skip_metropolis_pair(current, coordinates[l], lx)) continue;
        old_energy += energies_and_forces(current, coordinates[l], lx, ly, beta, false).energy;
        HC_radius = false;
    }
    old_energy += current.ex_field_coeff.energy;
    new_energy += candidate.ex_field_coeff.energy;
    return RanGen.Random() < exp(-(new_energy - old_energy) * beta);
}

int Metropolis_iteration(int &nPart, double &Lx, double &Ly, double &beta, vector <state> &coordinates,
                         NeighborGrid &neighbors, CellStatistics &stats, bool usualStep, double &center_of_mass_x)
{
//    double CC_max_coord = (Lx/16.0)*9.0, CC_min_coord = (Lx/16.0)*7.0;

    int trialPart = RanGen.IRandom(0,(nPart-1));
    double angle;
    bool angle_change = false;

    state new_coordinates = coordinates[trialPart]; // Make a clone of trail particle

    if (usualStep)
    {
      if(RanGen.Random() < 0.5) // Move or Rotate a molecule
        {
         new_coordinates.x = coordinates[trialPart].x + (2 * delta * RanGen.Random() - delta); // random(-delta; delta)
         new_coordinates.y = coordinates[trialPart].y + (2 * delta * RanGen.Random() - delta);
         // Apply periodic boundary conditions
         new_coordinates.x = PBC2D(Lx, new_coordinates.x);
         new_coordinates.y = PBC2D(Ly, new_coordinates.y);
  			 new_coordinates.damping_coeff = damping_field(new_coordinates.x, Lx); // Lambda^1/2
  			 new_coordinates.ex_field_coeff = external_field_and_mask(new_coordinates.x, new_coordinates.y, Lx); // u_ext + mask
  			 new_coordinates.stat_weight = weights_for_central_cell (new_coordinates.x, Lx);
        }
      else
        {
         angle = coordinates[trialPart].phi + delta_angle*(2.0 * RanGen.Random() - 1.0);
         if (angle < 0) {angle += 360.0;}
         if (angle > 360) {angle -= 360.0;}
         new_coordinates.phi = angle;
         new_coordinates.sin_phi = sin(new_coordinates.phi/180.0*PI);
         new_coordinates.cos_phi = cos(new_coordinates.phi/180.0*PI);
         angle_change = true;
        }
    }
    else
    {
      if (center_of_mass_x > Lx / 2.0)
      {
        new_coordinates.x = RanGen.Random() * Lx / 2.0;
      }
      else
      {
        new_coordinates.x = (1.0 + RanGen.Random()) * Lx / 2.0;
      }
    	new_coordinates.y = Ly * RanGen.Random();
    	new_coordinates.phi = 360.0*RanGen.Random();
    	new_coordinates.sin_phi = sin(new_coordinates.phi/180.0*PI);
    	new_coordinates.cos_phi = cos(new_coordinates.phi/180.0*PI);
      new_coordinates.damping_coeff = damping_field(new_coordinates.x, Lx); // Lambda^1/2
      new_coordinates.ex_field_coeff = external_field_and_mask(new_coordinates.x, new_coordinates.y, Lx); // u_ext + mask
      new_coordinates.stat_weight = weights_for_central_cell (new_coordinates.x, Lx);
    }

    if (accept_metropolis_trial(coordinates, neighbors, trialPart, new_coordinates, Lx, Ly, beta))
    {
        const state &current = coordinates[trialPart];
        for (int l : neighbors.query(current, new_coordinates))
        {
            if (l == trialPart) continue;
            const state &other = coordinates[l];
            if (skip_metropolis_pair(current, other, Lx) &&
                skip_metropolis_pair(other, new_coordinates, Lx)) continue;

            // Only accepted moves need the pair virials.
            HC_radius = false;
            results old_pair = energies_and_forces(current, other, Lx, Ly, beta, true);
            HC_radius = false;
            results new_pair = energies_and_forces(other, new_coordinates, Lx, Ly, beta, true);
            const results change = (new_pair - old_pair) / 2.0;
            const results before = other.en_and_pr;
            coordinates[l].en_and_pr = coordinates[l].en_and_pr + change;
            stats.neighbor_changed(l, other, before);
            new_coordinates.en_and_pr = new_coordinates.en_and_pr + change;
        }
        new_coordinates.en_and_pr = new_coordinates.en_and_pr +
            (new_coordinates.ex_field_coeff - coordinates[trialPart].ex_field_coeff);
        center_of_mass_x += (new_coordinates.x - current.x) / nPart;
        neighbors.move(trialPart, current, new_coordinates);
        stats.move(trialPart, current, new_coordinates, Lx);
        coordinates[trialPart] = new_coordinates;
        if (angle_change) ACCEPTANCE_RATIO_r[1] += 1.0;
        else ACCEPTANCE_RATIO_m[1] += 1.0;
    }
    else
    {
        if (angle_change) ACCEPTANCE_RATIO_r[0] += 1.0;
        else ACCEPTANCE_RATIO_m[0] += 1.0;
    }
    HC_radius = false;
    return 0;
}
