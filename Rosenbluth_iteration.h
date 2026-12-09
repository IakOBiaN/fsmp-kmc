#include <algorithm>

static int select_trial_particle(const vector <state> &coordinates, int nPart,
                                 double beta, vector <double> &mob_histogram,
                                 double &dt_out)
{
	double s = 0;
	for (int mol = 0; mol < nPart; mol++)
	{
		s += (2.0 * coordinates[mol].en_and_pr.energy - coordinates[mol].ex_field_coeff.energy) * beta;
	}
	s /= nPart;

	double sq = 0;
	for (int mol = 0; mol < nPart; mol++)
	{
		sq += exp((2.0 * coordinates[mol].en_and_pr.energy - coordinates[mol].ex_field_coeff.energy) * beta - s);
		mob_histogram[mol] = sq;
	}
	for (int mol = 0; mol < nPart; mol++)
	{
		mob_histogram[mol] /= sq;
	}

	double Rp = mob_histogram[nPart - 1] * RanGen.Random();
	vector <double>::iterator it = upper_bound(mob_histogram.begin(), mob_histogram.begin() + nPart, Rp);
	int idx = (int)(it - mob_histogram.begin());
	if (idx >= nPart) { idx = nPart - 1; }

	dt_out = exp(-s) / sq;
	return idx;
}

double Rosenbluth_iteration(double &Lx, double &Ly, int &nPart, vector <state> &coordinates, double &dt, double &beta, int & /*iter*/, int &trialPart, bool findTrialPart, double &center_of_mass_x)
{
	vector <double> mob_histogram(nPart);

	if (findTrialPart)
	{
		double unused_dt = 0;
		trialPart = select_trial_particle(coordinates, nPart, beta, mob_histogram, unused_dt);
	}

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

for (int l = 0; l < nPart; l++)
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
    for (int l = 0; l < nPart; l++)
      {
        if (l == trialPart){continue;}
        old_EP = energies_and_forces(coordinates[trialPart], coordinates[l], Lx, Ly, beta, true);
        new_EP = energies_and_forces(coordinates[l], new_coordinates, Lx, Ly, beta, true);
        delta_EP = (new_EP - old_EP)/2.0;
        coordinates[l].en_and_pr = coordinates[l].en_and_pr + delta_EP;
        new_coordinates.en_and_pr = new_coordinates.en_and_pr + delta_EP;
      }
		new_coordinates.en_and_pr = new_coordinates.en_and_pr + (new_coordinates.ex_field_coeff - coordinates[trialPart].ex_field_coeff);
		center_of_mass_x += (new_coordinates.x - coordinates[trialPart].x) / nPart;
		coordinates[trialPart] = new_coordinates;

		trialPart = select_trial_particle(coordinates, nPart, beta, mob_histogram, dt);
  }
  HC_radius = false;
  return dt;
}
