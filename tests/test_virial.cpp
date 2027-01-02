// Exercise the same single translation unit as the command-line engine.
#define main fsmp_main
#include "../fsmp.cpp"
#undef main

static double inverse_rt = 1.0 / (300.0 * R);

static void check(bool ok, const char *what)
{
    if (!ok) { cerr << "FAIL: " << what << endl; exit(1); }
}

static void close_to(double value, double expected, double tolerance, const char *what)
{
    if (!(abs(value - expected) <= tolerance))
    {
        cerr << setprecision(15) << "FAIL: " << what << ", got " << value
             << ", expected " << expected << " +/- " << tolerance << endl;
        exit(1);
    }
}

// Periodic in each angle and invariant under (a,b) -> (b+180,a+180).
// The last two planes have different angle dependence to test the tail terms.
static void synthetic_grid(int period)
{
    ff_fold_deg = period;
    ff_nang = 13;
    da = period / 12.0;
    min_dist = 5;
    dr = 0.5;
    cut_index = 10;
    max_dist = min_dist + cut_index * dr;
    configure_cutoff();
    min_dist_2 = min_dist * min_dist;
    max_dist_2 = max_dist * max_dist;
    forcefield.values64.assign((cut_index + 2) * ff_nang * ff_nang, 0);
    for (int k = 0; k <= cut_index; ++k)
        for (int i = 0; i < ff_nang; ++i)
            for (int j = 0; j < ff_nang; ++j)
            {
                double a = (i % 12) * PI / 6, b = (j % 12) * PI / 6;
                forcefield.values64[ff_index(k,i,j)] = (k*k + 5) * (4 + sin(a) - sin(b)) + (k+3)*cos(a-b)
                          + 0.1*k*k*k*cos(a)*cos(b);
            }
}

// Differentiate the energy under an axial strain, scaling the periodic
// images too. The molecular orientations and damping coefficients stay fixed.
static void check_pair(double r, double a, double b, double ly = 60, double origin = 28)
{
    double lx = 60;
    state A = {}, B = {};
    A.x = origin; A.y = 1;
    B.x = A.x + 0.6*r; B.y = A.y + 0.8*r;
    const double direction = atan2(0.8, 0.6) * 180.0 / PI;
    A.phi = a + direction; B.phi = b + direction;
    A.damping_coeff = damping_field(A.x, lx);
    B.damping_coeff = damping_field(B.x, lx);
    auto energy = [&](double sx, double sy) {
        state m = A, n = B;
        m.x *= sx; n.x *= sx; m.y *= sy; n.y *= sy;
        double x = lx*sx, y = ly*sy;
        return energies_and_forces(m, n, x, y, inverse_rt, false).energy;
    };
    results v = energies_and_forces(A, B, lx, ly, inverse_rt, true);
    results reverse = energies_and_forces(B, A, lx, ly, inverse_rt, true);
    close_to(v.energy, energy(1,1), 1e-10, "energy-only path");
    close_to(v.energy, reverse.energy, 1e-9, "exchange energy");
    close_to(v.p_X, reverse.p_X, 1e-8, "exchange X");
    close_to(v.p_Y, reverse.p_Y, 1e-8, "exchange Y");
    const double h = 1e-7;
    // At a knot a symmetric difference approaches the mean slope to O(h).
    close_to(v.p_X, (energy(1-h,1) - energy(1+h,1))/(2*h), 0.002, "strain X");
    close_to(v.p_Y, (energy(1,1-h) - energy(1,1+h))/(2*h), 0.002, "strain Y");
    check(!HC_radius, "unexpected overlap in strain test");
}

static void check_switch()
{
    check(!shifted_force && switch_percent == 25, "default cutoff");
    synthetic_grid(120);
    fill(forcefield.values64.begin(), forcefield.values64.end(), -4.0);
    state a = {}, b = {};
    a.damping_coeff = 1;
    b.damping_coeff = 0.5;
    double length = 60;
    auto at = [&](double x) {
        b.x = x;
        return energies_and_forces(a, b, length, length, inverse_rt, true);
    };
    // The grid covers [5,10]. Only the final 1.25 A should be switched.
    for (double r : {6.25, 8.75})
    {
        results v = at(r);
        check(v.energy == -2 && v.p_X == 0 && v.p_Y == 0, "unchanged interior");
    }
    results mid = at(9.375);
    close_to(mid.energy, -1, 1e-12, "half switch");
    close_to(mid.p_X, -9.375 * 3, 1e-12, "radial switch force");
    check(mid.p_Y == 0, "no transverse force for a constant table");
    results edge = at(10 - 1e-7);
    check(abs(edge.energy) < 1e-18 && abs(edge.p_X) < 1e-10, "smooth cutoff");
    switch_percent = 40;
    configure_cutoff();
    close_to(at(9).energy, -1, 1e-12, "custom switch width");
    switch_percent = 25;
    configure_cutoff();
}

static void check_limits()
{
    state a = {}, b = {};
    double length = 60;
    a.damping_coeff = b.damping_coeff = 1;
    b.x = max_dist;
    results v = energies_and_forces(a, b, length, length, inverse_rt, true);
    check(v.energy == 0 && v.p_X == 0 && v.p_Y == 0, "cutoff");
    b.x = min_dist;
    v = energies_and_forces(a, b, length, length, inverse_rt, true);
    check(HC_radius && v.energy == E_INF/inverse_rt && v.p_X == 0 && v.p_Y == 0, "hard core");
    HC_radius = false;
    b.damping_coeff = 0;
    v = energies_and_forces(a, b, length, length, inverse_rt, true);
    check(!HC_radius && v.energy == 0 && v.p_X == 0 && v.p_Y == 0, "zero damping");

    // A clipped raw energy has zero slope, but its tail still varies with r.
    for (int i = 0; i < ff_nang; ++i)
        for (int j = 0; j < ff_nang; ++j)
        {
            forcefield.values64[ff_index(2,i,j)] = 3*E_INF/inverse_rt;
            forcefield.values64[ff_index(3,i,j)] = 2*E_INF/inverse_rt;
            forcefield.values64[ff_index(cut_index-1,i,j)] = 0;
            forcefield.values64[ff_index(cut_index,i,j)] = 10;
        }
    b.x = 6.25;
    b.damping_coeff = 0.5;
    v = energies_and_forces(a, b, length, length, inverse_rt, true);
    close_to(v.p_X, shifted_force ? 0.5*b.x*10/dr : 0, 1e-9, "clipped plateau");
    b.damping_coeff = 1;
    v = energies_and_forces(a, b, length, length, inverse_rt, true);
    check(v.energy == E_INF/inverse_rt && v.p_X == 0 && v.p_Y == 0, "total energy cap");
}

static void check_periodic_overlap()
{
    synthetic_grid(120); // hard-core radius 5, cutoff 10
    double lx = 12, ly = 14;
    state a = {}, b = {};
    a.damping_coeff = b.damping_coeff = 1;
    a.x = 1; a.y = 13;
    b.x = 10; b.y = 3;

    // The nearest image crosses both boundaries, with offsets (-3, 4).
    HC_radius = false;
    check_HC(a, b, lx, ly);
    check(HC_radius, "periodic corner at hard-core radius");
    b.x = nextafter(10.0, 0.0);
    check_HC(a, b, lx, ly);
    check(HC_radius, "previous overlap preserved");
    HC_radius = false;
    check_HC(a, b, lx, ly);
    check(!HC_radius, "just outside periodic hard core");

    b.x = 11;
    check_HC(b, a, lx, ly);
    check(HC_radius, "reversed periodic overlap");
    HC_radius = false;
    b.damping_coeff = 0;
    check_HC(a, b, lx, ly);
    check(!HC_radius, "zero damping suppresses periodic overlap");
}

static void check_neighbor_grid()
{
    // Cross two 64-bit word boundaries and leave one extra storage slot.
    const int n = 130;
    vector<state> c(n + 1);
    auto point = [](double x, double y) {
        state p{};
        p.x = x;
        p.y = y;
        p.damping_coeff = 1;
        return p;
    };
    c[0] = point(0, 0);
    c[63] = point(109, 87);
    c[64] = point(10, 0); // exactly at the cutoff from the origin
    c[65] = point(0, 44);
    c[127] = point(55, 44);
    c[128] = point(55, 1);
    c[n] = c[0];
    NeighborGrid grid(c, n, 110, 88, 10);
    auto ids = [](NeighborGrid::Candidates range) {
        vector<int> result;
        for (int i : range) result.push_back(i);
        return result;
    };
    const state origin = c[0], far = c[127];
    check(ids(grid.query(point(110, 88))) == vector<int>({0, 63, 64}), "periodic corner");
    check(ids(grid.query(origin, c[63])) == vector<int>({0, 63, 64}), "no duplicate neighbors");
    check(ids(grid.query(origin, far)) == vector<int>({0, 63, 64, 127}), "old and new neighbors");
    check(ids(grid.query(c[129])).empty(), "no interactions for zero damping");

    auto move_to = [&](int i, const state &to) {
        grid.move(i, c[i], to);
        c[i] = to;
    };
    move_to(63, far);
    move_to(0, state{});
    move_to(129, origin);
    check(ids(grid.query(origin)) == vector<int>({64, 129}), "update gas membership");
    check(ids(grid.query(c[0], far)) == vector<int>({63, 127}), "move from gas to crystal");

    // Compress Y until all rows must be included, then collapse X as well.
    for (auto &p : c) p.y /= 4;
    grid.rebuild(c, n, 110, 22, 10);
    check(ids(grid.query(origin)) == vector<int>({64, 65, 129}), "strip search after resizing");
    for (auto &p : c) p.x /= 10;
    grid.rebuild(c, n, 11, 22, 10);
    check(ids(grid.query(origin)) == vector<int>({63, 64, 65, 127, 128, 129}), "single search cell");
}

static void check_metropolis_trial()
{
    synthetic_grid(360);
    double length = 60;
    vector<state> c(2);
    c[0].damping_coeff = c[1].damping_coeff = 1;
    c[1].x = 6.25;
    state candidate = c[1];

    // A deliberately asymmetric grid makes reversing either pair observable.
    // For the old pair (1,0) the direction is 180 degrees. The energy stored
    // by the full calculation uses (0,1), whose direction is zero.
    fill(forcefield.values64.begin(), forcefield.values64.end(), 0.0);
    for (int k : {2, 3})
    {
        forcefield.values64[ff_index(k, 6, 6)] = 35 / inverse_rt;
        forcefield.values64[ff_index(k, 0, 0)] = -35 / inverse_rt;
    }
    c[1].en_and_pr = energies_and_forces(c[0], c[1], length, length, inverse_rt, true) / 2.0;
    auto accept = [&]() {
        NeighborGrid neighbors(c, 2, length, length, max_dist);
        return accept_metropolis_trial(c, neighbors, 1, candidate, length, length, inverse_rt);
    };
    RanGen.RandomInit(5123);
    CRandomSFMT0 reference(5123);
    candidate.x = length - 1;
    check(!skip_metropolis_pair(candidate, c[0], length), "wrapped old pair");
    check(!accept() && !HC_radius, "wrapped trial overlap");
    candidate.x = 20;
    check(skip_metropolis_pair(c[0], candidate, length), "distant trial pair");
    check(accept(), "old pair order in Metropolis");
    reference.Random();
    c[1].x = 20;
    candidate.x = 6.25;
    check(accept(), "new pair order in Metropolis");
    reference.Random();
    check(RanGen.Random() == reference.Random(), "overlap consumes no acceptance draw");
}

// Independent reference using a fresh maximum shift and a linear search.
static int reference_trial(const vector<state> &c, int n, double beta, double r, double &dt)
{
    vector<double> prefix(n);
    for (int i = 0; i < n; ++i)
        prefix[i] = (2 * c[i].en_and_pr.energy - c[i].ex_field_coeff.energy) * beta;
    const double largest = *max_element(prefix.begin(), prefix.end());
    double total = 0;
    for (double &v : prefix)
    {
        total += exp(v - largest);
        v = total;
    }
    dt = exp(-largest - log(total));
    int expected = 0;
    while (expected < n - 1 && prefix[expected] / total <= r) ++expected;
    return expected;
}

// Compare the cached sampler with a fresh, max-shifted distribution on
// every draw. A separate generator also checks the number of draws used.
static void check_trial_sampler()
{
    const int n = 4;
    vector<state> c(n + 1);
    c[n].en_and_pr.energy = 1000; // inactive storage, as in the engine
    TrialParticleSampler sampler(n);
    RanGen.RandomInit(9173);
    CRandomSFMT0 reference(9173);
    auto compare = [&](double beta) {
        for (int i = 0; i < n; ++i) sampler.update_weight(i, c[i], beta);
        for (int draw = 0; draw < 32; ++draw)
        {
            double expected_dt;
            int expected = reference_trial(c, n, beta, reference.Random(), expected_dt);
            double dt = 0;
            check(sampler.select(c, beta, dt) == expected, "cached kMC selection");
            check(sampler.current_trial(c, beta) == expected, "reuse pending kMC selection");
            close_to(dt / expected_dt, 1, 2e-13, "cached kMC time");
        }
    };

    compare(1);
    c[1].en_and_pr.energy = 0.75;
    compare(1);
    c[1].ex_field_coeff.energy = 3;
    compare(1);
    compare(0.25);

    // Unchanged weights also need rebuilding on a change of scale.
    c[2].en_and_pr.energy = 355;
    compare(1);
    c[2].en_and_pr.energy = 0;
    compare(1);
    // exp(710) overflows but exp(710) / 4 is representable.
    for (int i = 0; i < n; ++i)
    {
        c[i].en_and_pr.energy = -355;
        c[i].ex_field_coeff.energy = 0;
    }
    compare(1);
    c[0].en_and_pr.energy = 1;
    compare(1);
    c[0].en_and_pr.energy = -355;
    compare(1);

    // Only one molecule has nonzero weight at each of these four draws.
    // A resize followed by MMC should still require just one fresh draw.
    c[0].en_and_pr.energy = 355;
    double dt = 0;
    sampler.update_weight(0, c[0], 1);
    check(sampler.select(c, 1, dt) == 0, "selection before resize");
    c[0].en_and_pr.energy = -355;
    c[1].en_and_pr.energy = 355;
    sampler.invalidate_weights();
    check(sampler.current_trial(c, 1) == 0, "energy refresh preserves pending trial");
    check(sampler.select(c, 1, dt) == 1, "new weights after energy refresh");
    c[1].en_and_pr.energy = -355;
    c[2].en_and_pr.energy = 355;
    sampler.invalidate_trial();
    sampler.invalidate_trial();
    check(sampler.current_trial(c, 1) == 2, "resample after external changes");
    c[2].en_and_pr.energy = -355;
    c[3].en_and_pr.energy = 355;
    TrialParticleSampler next_point(n);
    check(next_point.current_trial(c, 1) == 3, "fresh selection at next point");
    for (int i = 0; i < 4; ++i) reference.Random();
    check(RanGen.Random() == reference.Random(), "no extra draws on invalidation or retry");
}

// A float64 input must keep bits beyond the precision of float32. Load it
// before the float32 demo in check_updates to exercise switching formats.
static void check_double_grid()
{
    const char *path = "build/test_double_grid.bin";
    const uint32_t header[] = {2, 0, 3, 3};
    const double axes[] = {5, 0.5, 180, 360};
    const char padding[12] = {};
    double nodes[27] = {};
    nodes[14] = 1.0 + ldexp(1.0, -30);
    ofstream out(path, ios::binary);
    out.write("FSMP", 4);
    out.write(reinterpret_cast<const char *>(header), sizeof(header));
    out.write(reinterpret_cast<const char *>(axes), sizeof(axes));
    out.write(padding, sizeof(padding));
    out.write(reinterpret_cast<const char *>(nodes), sizeof(nodes));
    out.close();
    check(out.good(), "write double grid");

    read_forcefield(path, forcefield, ff_nang, min_dist, max_dist, dr, da, ff_fold_deg);
    check(forcefield.values32.empty() && forcefield.values64.size() == 36, "double grid storage");
    check(FF(1, 1, 2) == nodes[14], "full double precision");
    check(interpolation(1, 180, 270, inverse_rt) == 0.5 * nodes[14], "double grid interpolation");
    check(FF(3, 2, 2) == 0, "double grid guard");
}

static void check_statistics_regions()
{
    // Lx = 32 makes the distance to the center equal to the field coordinate.
    double lx = 32;
    lambda0 = 0.5;
    lambdam = 0;
    u_m = -8;
    vector<state> c;
    for (int k : {0, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14})
    {
        state p{};
        p.x = 16 + k;
        p.damping_coeff = damping_field(p.x, lx);
        p.ex_field_coeff = external_field(p.x, lx);
        p.stat_weight = weights_for_central_cell(p.x, lx);
        p.en_and_pr.energy = p.ex_field_coeff.energy + 8;
        c.push_back(p);
    }
    const int n = 10; // k = 14 is spare storage
    CellStatistics stats(c, n, lx);
    const CellSums &s = stats.current();
    check(s.central_count == 1.5 && s.central.energy == 12, "weighted central statistics");
    check(s.gas_count == 1 && s.transition_count == 4, "strict region boundaries");
    // The two damping ramps contribute -4 and -12, the external field -3.
    close_to(s.interface_pressure(), -19, 1e-12, "interface pressure from both fields");

    const results before = c[3].en_and_pr;
    c[3].en_and_pr.energy += 2;
    stats.neighbor_changed(3, c[3], before);
    close_to(s.interface_pressure(), -20, 1e-12, "neighbor energy affects interface pressure");
    stats.move(3, c[3], c[9], lx);
    c[3] = c[9];
    check(s.gas_count == 2 && s.transition_count == 3, "transfer between regions");
    close_to(s.interface_pressure(), -12, 1e-12, "remove both gradients on transfer");

    c[0].en_and_pr.energy += 1;
    stats.recompute_sums(c);
    check(s.central.energy == 13, "refresh sums after full energy calculation");
    lambda0 = 0.25;
    c[6].damping_coeff = damping_field(c[6].x, lx);
    c[6].en_and_pr.energy = c[6].ex_field_coeff.energy + 4;
    stats.rebuild(c, n, lx);
    close_to(s.interface_pressure(), -6, 1e-12, "refresh gradients after field change");
}

static void check_simulation_size()
{
    static_assert(mc_iterations(10000000, 264) == 2640000000LL, "long MC run");
    static_assert(mc_iterations(1000, 5000000) == 5000000000LL, "large balance window");

    vector<double> params = {1, 11, 19, 0, 0, 90};
    vector<state> c;
    double lx, ly;
    uc_in_x = 100; uc_in_y = 51;
    generate_elongated_cell(params, c, lx, ly);
    check(c.size() == 5100 && c.back().phi == 90, "cell above the old molecule limit");
    uc_in_x = 2; uc_in_y = 2;
    generate_elongated_cell(params, c, lx, ly);
    check(c.size() == 4, "only the current cell's molecules are active");
}

static void check_updates()
{
    read_forcefield("../samples/potentials/TMA_simple_2020_coarse_demo.v2.bin",
                    forcefield, ff_nang, min_dist, max_dist, dr, da, ff_fold_deg);
    min_dist_2 = min_dist*min_dist;
    max_dist_2 = max_dist*max_dist;
    cut_index = int(round((max_dist-min_dist)/dr));
    configure_cutoff();
    check(forcefield.values64.empty() &&
          forcefield.values32.size() == size_t(cut_index + 2) * ff_nang * ff_nang,
          "single precision grid storage");
    check(FF(cut_index + 1, 0, 0) == 0, "single precision grid guard");
    vector<double> params;
    read_cell_file("../samples/cells/TMA_HCP_simple_2020.cell", params);
    uc_in_x = 12; uc_in_y = 8; free_space = 0.24;
    lambda0 = sqrt(1.0/3); lambdam = 0; u_m = -10000;
    delta = 2; delta_angle = 60;
    int n = int(params[0])*uc_in_x*uc_in_y;
    vector<state> c(n);
    double lx, ly;
    generate_elongated_cell(params, c, lx, ly);
    PotentialEnergy(n, lx, ly, c, inverse_rt);
    double cm = center_of_mass(n, c);
    NeighborGrid neighbors(c, n, lx, ly, max_dist);
    CellStatistics stats(c, n, lx);
    RanGen.RandomInit(12345);

    // Compare the incremental sums with a fresh scan of the same stored
    // energies, so that drift in the pair updates is tested separately.
    auto check_sums = [&]() {
        const CellSums full = CellStatistics(c, n, lx).current();
        const CellSums &s = stats.current();
        close_to(s.central_count, full.central_count, 1e-10, "central count");
        close_to(s.central.energy, full.central.energy, 1e-5, "central energy");
        close_to(s.central.p_X, full.central.p_X, 1e-5, "central X");
        close_to(s.central.p_Y, full.central.p_Y, 1e-5, "central Y");
        check(s.gas_count == full.gas_count && s.transition_count == full.transition_count,
              "gas and transition counts");
        close_to(s.gas.energy, full.gas.energy, 1e-5, "gas energy");
        close_to(s.gas.p_X, full.gas.p_X, 1e-5, "gas X");
        close_to(s.gas.p_Y, full.gas.p_Y, 1e-5, "gas Y");
        close_to(s.transition_energy, full.transition_energy, 1e-5, "transition energy");
        close_to(s.transition_px, full.transition_px, 1e-5, "transition X");
        close_to(s.interface_pressure(), full.interface_pressure(), 1e-7, "interface pressure");
    };

    auto recompute = [&]() {
        vector<state> fresh = c;
        PotentialEnergy(n, lx, ly, fresh, inverse_rt);
        check(!HC_radius, "unexpected overlap after moves");
        for (int i = 0; i < n; ++i)
        {
            const results &stored = c[i].en_and_pr, &full = fresh[i].en_and_pr;
            close_to(stored.energy, full.energy, 1e-5, "updated energy");
            close_to(stored.p_X, full.p_X, 1e-5, "updated X");
            close_to(stored.p_Y, full.p_Y, 1e-5, "updated Y");
        }
    };
    for (int i = 0; i < 500; ++i)
    {
        Metropolis_iteration(n, lx, ly, inverse_rt, c, neighbors, stats, true, cm);
        check_sums();
    }
    check(ACCEPTANCE_RATIO_m[1] > 0 && ACCEPTANCE_RATIO_r[1] > 0, "Metropolis moves");
    recompute();
    TrialParticleSampler sampler(n);
    CRandomSFMT0 reference = RanGen;
    double expected_dt;
    int expected = reference_trial(c, n, inverse_rt, reference.Random(), expected_dt);
    int moves = 0;
    double dt = 0;
    for (int i = 0; i < 3000; ++i)
    {
        Rosenbluth_iteration(lx, ly, n, c, neighbors, stats, dt, inverse_rt, sampler, cm);
        check_sums();
        for (int j = 0; j < 3; ++j) reference.Random(); // x, y, angle
        if (dt > 0)
        {
            ++moves;
            expected = reference_trial(c, n, inverse_rt, reference.Random(), expected_dt);
            close_to(dt / expected_dt, 1, 2e-13, "incremental kMC time");
        }
        check(sampler.current_trial(c, inverse_rt) == expected, "incremental kMC selection");
    }
    check(moves > 0 && moves < 3000, "both kMC moves and overlaps");
    check(RanGen.Random() == reference.Random(), "kMC overlaps retry without a fresh draw");
    recompute();

    // A single sampled height still needs the normal pressure correction.
    const BalancePressures expand = {0, 2, 1, 0};
    HeightBalance short_run;
    close_to(short_run.next(100, expand, true, true), 100.005, 1e-12, "single height");

    // Only the final correction uses the mean of the sampled, pre-resize heights.
    HeightBalance heights;
    heights.next(90, expand, false, false);
    heights.next(99, expand, true, false);
    close_to(heights.next(100, expand, true, false), 100.005, 1e-12, "intermediate height");
    close_to(heights.next(104, expand, true, true), 101, 1e-12, "mean height");

    // Both directions of pressure balancing must preserve the X profile.
    stabilization_mask = true;
    generate_elongated_cell(params, c, lx, ly);
    PotentialEnergy(n, lx, ly, c, inverse_rt);
    check(mask_ready, "stabilization mask initialized");
    for (int direction : {1, -1})
    {
        const double old_lx = lx, old_ly = ly, scale = 1 + direction * 0.00005;
        const vector<state> before = c;
        // Choose a virial X that would give the opposite correction.
        // In units of RT per central area, Pg = 0.5 and the field adds 3.
        const double rt = 1 / inverse_rt;
        const double unit = rt * 1e23 / (N_a * (lx / 4) * ly);
        const auto p = balance_pressures((1 + direction) * rt, (1 + direction * 0.25) * rt,
                                         3 * rt / (lx / 4), 2.5, 0.5, lx, ly, inverse_rt);
        close_to(p.gas, 0.5 * unit, 1e-12, "ideal gas pressure");
        close_to(p.analytical_x, 3.5 * unit, 1e-12, "gas plus interface");
        close_to(p.virial_x, (3.5 + direction) * unit, 1e-12, "full virial X");
        close_to(p.virial_y, (3.5 + direction * 0.25) * unit, 1e-12, "full virial Y");
        HeightBalance balance;
        resize_y(balance.next(ly, p, false, true), lx, ly, n, c, inverse_rt);
        check(lx == old_lx, "fixed Lx");
        close_to(ly, old_ly * scale, 1e-12, "Ly correction");
        for (int i = 0; i < n; ++i)
        {
            check(c[i].x == before[i].x, "fixed molecule X");
            close_to(c[i].y, before[i].y * scale, 1e-12, "scaled molecule Y");
        }
        check(mask_cell_x == params[1], "fixed mask period X");
        close_to(mask_cell_y, ly / uc_in_y, 1e-12, "scaled mask period Y");
        for (size_t i = 0; i < mask_site_x.size(); ++i)
        {
            check(mask_site_x[i] == c[i].x, "fixed mask site X");
            close_to(mask_site_y[i], c[i].y, 1e-12, "scaled mask site Y");
        }
        recompute();
    }
}

int main()
{
    lambda0 = sqrt(1.0/3);
    check_switch();
    for (bool legacy : {true, false})
    {
      shifted_force = legacy;
      for (int period : {120, 360})
      {
        synthetic_grid(period);
        const double below = nextafter(ff_fold_deg, 0.0);
        const double above = nextafter(ff_fold_deg, 2 * ff_fold_deg);
        check(folded_angle(below) == below, "angle just below period");
        check(folded_angle(-below) == ff_fold_deg - below, "negative angle within period");
        check(folded_angle(ff_fold_deg) == 0 && folded_angle(-ff_fold_deg) == 0, "full period");
        check(folded_angle(above) == above - ff_fold_deg, "angle just above period");
        check(folded_angle(-above) == below, "negative angle beyond period");
        check_pair(6.33, 0.47*da, 2.12*da);
        check_pair(7.0, 2.23*da, 3.7*da);
        check_pair(7.25, 0, -2.4*da);
        check_pair(7.25, 3.6*da, 2*period);
        check_pair(7.0, -period, 3*da);
        check_pair(9.75, 1.8*da, 0);
        check_pair(8.75, 1.47*da, 2.21*da);
        check_pair(9.31, 1.47*da, 2.21*da);
        check_pair(9.31, 1.47*da, 2.21*da, 60, 16);
        check_pair(6.33, 0.47*da, 2.12*da, 60, 16); // transition zone
        check_pair(7.21, 1.1*da, 7.4*da, 13); // two periodic images
        check_limits();
      }
    }
    check_periodic_overlap();
    check_neighbor_grid();
    check_metropolis_trial();
    check_trial_sampler();
    check_double_grid();
    check_statistics_regions();
    check_simulation_size();
    check_updates();
    cout << "OK  pair virials, symmetry, grid boundaries and MC updates" << endl;
}
