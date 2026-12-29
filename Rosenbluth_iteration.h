#include <algorithm>

// One sampler per temperature/field point. Its size is the active particle
// count, which can be smaller than the allocated coordinates array.
class TrialParticleSampler
{
    struct Weight {
        double z = 0;
        double value = 1;
    };
    vector<Weight> weights;
    vector<double> cumulative;
    const double shift_limit = 0.5 * log(DBL_MAX);
    double shift = 0;
    int pending_trial = -1;
    bool refresh_all = true;
    size_t first_changed = 0;

    static double exponent(const state &m, double beta)
    {
        return (2.0 * m.en_and_pr.energy - m.ex_field_coeff.energy) * beta;
    }

    void refresh(const vector<state> &coordinates, double beta)
    {
        double largest = -DBL_MAX;
        for (size_t i = 0; i < weights.size(); ++i)
        {
            weights[i].z = exponent(coordinates[i], beta);
            largest = max(largest, weights[i].z);
        }
        // Keep half the exponent range in reserve for the sum of weights.
        if (abs(largest - shift) > shift_limit) shift = largest;
        for (Weight &w : weights) w.value = exp(w.z - shift);
        first_changed = 0;
        refresh_all = false;
    }

public:
    explicit TrialParticleSampler(int n) : weights(n), cumulative(n) {}

    // A kMC overlap retries the same molecule. Changes outside kMC
    // invalidate the draw, so the next attempt samples the new state.
    void invalidate_trial()
    {
        pending_trial = -1;
        invalidate_weights();
    }

    // A full energy recalculation may change rounding without invalidating
    // the pending molecule. Refresh its distribution on the next draw.
    void invalidate_weights() { refresh_all = true; }

    void update_weight(size_t i, const state &m, double beta)
    {
        if (refresh_all) return;
        Weight &w = weights[i];
        const double z = exponent(m, beta);
        if (w.z == z) return;

        // Only a new high exponent or loss of the last sufficiently large
        // one can require a different common shift. Check the full set then.
        if (z - shift > shift_limit || (z - shift < -shift_limit && w.z - shift >= -shift_limit))
        {
            invalidate_weights();
            return;
        }
        w.z = z;
        w.value = exp(z - shift);
        first_changed = min(first_changed, i);
    }

    int current_trial(const vector<state> &coordinates, double beta)
    {
        if (pending_trial < 0)
        {
            double unused_dt;
            select(coordinates, beta, unused_dt);
        }
        return pending_trial;
    }

    int select(const vector<state> &coordinates, double beta, double &dt_out)
    {
        if (refresh_all) refresh(coordinates, beta);

        // Keep the original summation order, including its rounding.
        double sum = first_changed ? cumulative[first_changed - 1] : 0.0;
        for (size_t i = first_changed; i < weights.size(); ++i)
        {
            sum += weights[i].value;
            cumulative[i] = sum;
        }
        first_changed = weights.size();

        // Combining the exponents avoids overflowing exp(-shift) when the
        // reciprocal of the total rate is still representable.
        dt_out = shift == 0 ? 1.0 / sum : exp(-shift - log(sum));

        // Normalize only the prefixes probed by the binary search.
        const auto it = upper_bound(cumulative.begin(), cumulative.end(), RanGen.Random(),
                                    [sum](double r, double prefix) { return r < prefix / sum; });
        pending_trial = it == cumulative.end() ? int(cumulative.size()) - 1 : int(it - cumulative.begin());
        return pending_trial;
    }
};

double Rosenbluth_iteration(double &Lx, double &Ly, int &nPart, vector <state> &coordinates,
                            NeighborGrid &neighbors, CellStatistics &stats, double &dt, double &beta, TrialParticleSampler &sampler,
                            double &center_of_mass_x)
{
	const int trialPart = sampler.current_trial(coordinates, beta);

	state new_coordinates = coordinates[trialPart]; // Make a clone of trail particle
	results delta_EP;
	results old_EP;
	results new_EP;
	results old_EP_Part;
	results new_EP_Part;
	// Move or Rotate a molecule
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

  for (int l : neighbors.query(new_coordinates))
  {
		if (l == trialPart){continue;}
		check_HC(coordinates[l], new_coordinates, Lx, Ly);
		if (HC_radius == true ){break;}
  }
  if (HC_radius)
  {
    dt = 0.0;
  }
  else
  {
    for (int l : neighbors.query(coordinates[trialPart], new_coordinates))
      {
        if (l == trialPart){continue;}
        old_EP = energies_and_forces(coordinates[trialPart], coordinates[l], Lx, Ly, beta, true);
        new_EP = energies_and_forces(coordinates[l], new_coordinates, Lx, Ly, beta, true);
        delta_EP = (new_EP - old_EP)/2.0;
        const results before = coordinates[l].en_and_pr;
        coordinates[l].en_and_pr = coordinates[l].en_and_pr + delta_EP;
        stats.neighbor_changed(l, coordinates[l], before);
        if (before.energy != coordinates[l].en_and_pr.energy)
            sampler.update_weight(l, coordinates[l], beta);
        new_coordinates.en_and_pr = new_coordinates.en_and_pr + delta_EP;
      }
		new_coordinates.en_and_pr = new_coordinates.en_and_pr + (new_coordinates.ex_field_coeff - coordinates[trialPart].ex_field_coeff);
		center_of_mass_x += (new_coordinates.x - coordinates[trialPart].x) / nPart;
		neighbors.move(trialPart, coordinates[trialPart], new_coordinates);
		stats.move(trialPart, coordinates[trialPart], new_coordinates, Lx);
		coordinates[trialPart] = new_coordinates;

		sampler.update_weight(trialPart, coordinates[trialPart], beta);
		sampler.select(coordinates, beta, dt);
  }
  HC_radius = false;
  return dt;
}
