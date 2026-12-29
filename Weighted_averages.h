void weighted_averages_in_central_cell(vector <state> &coordinates, int &nPart, double & /*Lx*/, double & /*Ly*/)
{
	EN_AND_PR_counter.energy = 0;
	EN_AND_PR_counter.p_X = 0;
	EN_AND_PR_counter.p_Y = 0;
	nPart_in_central_cell = 0;
	for (int mol = 0; mol < nPart; mol++)
	{
		EN_AND_PR_counter.energy += coordinates[mol].en_and_pr.energy*coordinates[mol].stat_weight;
		EN_AND_PR_counter.p_X += coordinates[mol].en_and_pr.p_X*coordinates[mol].stat_weight;
		EN_AND_PR_counter.p_Y += coordinates[mol].en_and_pr.p_Y*coordinates[mol].stat_weight;
		nPart_in_central_cell += coordinates[mol].stat_weight;
	}
}

// Instantaneous sums for one configuration. Time weighting remains in the
// simulation loop, including the separate balance and production windows.
struct CellSums
{
    double central_count = 0, gas_count = 0, transition_count = 0;
    results central, gas;
    double transition_energy = 0, transition_px = 0;
    double dp_lambda = 0, dp_external = 0;

    double interface_pressure() const { return dp_lambda + dp_external / 2.0; }
};

class CellStatistics
{
    vector<FieldWeights> weights;
    CellSums sums;

    void accumulate(const state &p, const FieldWeights &field, double sign)
    {
        const results &e = p.en_and_pr;
        const double w = p.stat_weight;
        if (w != 0)
        {
            sums.central_count += sign * w;
            sums.central.energy += sign * (e.energy * w);
            sums.central.p_X += sign * (e.p_X * w);
            sums.central.p_Y += sign * (e.p_Y * w);
        }
        if (field.gas)
        {
            sums.gas_count += sign;
            sums.gas.energy += sign * e.energy;
            sums.gas.p_X += sign * e.p_X;
            sums.gas.p_Y += sign * e.p_Y;
        }
        if (field.transition)
        {
            sums.transition_count += sign;
            sums.transition_energy += sign * e.energy;
            sums.transition_px += sign * e.p_X;
        }
        sums.dp_lambda += sign * field.damping_pressure(p, e.energy);
        sums.dp_external += sign * field.external_gradient;
    }

public:
    CellStatistics(const vector<state> &positions, int n, double lx)
    {
        // Only the first n positions are active.
        weights.reserve(n);
        rebuild(positions, n, lx);
    }

    const CellSums &current() const { return sums; }

    // Refresh field gradients as well after a box or external-field change.
    void rebuild(const vector<state> &positions, int n, double lx)
    {
        weights.clear();
        for (int i = 0; i < n; ++i) weights.emplace_back(positions[i].x, lx);
        recompute_sums(positions);
    }

    // Sum in molecule order to bound roundoff without recalculating pairs.
    void recompute_sums(const vector<state> &positions)
    {
        sums = CellSums{};
        for (size_t i = 0; i < weights.size(); ++i)
            accumulate(positions[i], weights[i], 1);
    }

    void move(int id, const state &from, const state &to, double lx)
    {
        FieldWeights &field = weights[id];
        accumulate(from, field, -1);
        if (from.x != to.x) field = FieldWeights(to.x, lx);
        accumulate(to, field, 1);
    }

    // A neighbor stays in its region. Use the actual stored values on
    // either side of the update, including rounding of the pair addition.
    void neighbor_changed(int id, const state &p, const results &before)
    {
        const results &after = p.en_and_pr;
        const FieldWeights &field = weights[id];
        const double w = p.stat_weight;
        if (w != 0)
        {
            sums.central.energy += after.energy * w - before.energy * w;
            sums.central.p_X += after.p_X * w - before.p_X * w;
            sums.central.p_Y += after.p_Y * w - before.p_Y * w;
        }
        if (field.gas)
        {
            sums.gas.energy += after.energy - before.energy;
            sums.gas.p_X += after.p_X - before.p_X;
            sums.gas.p_Y += after.p_Y - before.p_Y;
        }
        if (field.transition)
        {
            sums.transition_energy += after.energy - before.energy;
            sums.transition_px += after.p_X - before.p_X;
        }
        if (field.damping_gradient != 0)
            sums.dp_lambda += field.damping_pressure(p, after.energy) - field.damping_pressure(p, before.energy);
    }
};
