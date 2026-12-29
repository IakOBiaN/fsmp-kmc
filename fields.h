double damping_field (double x, double &Lx)
{
	// return 0 - for ideal gas
	// return 1 - for original interactions
	// lambda0 is actually sqrt(lambda0), the same is true for lambdam

	double abs_x;
	if (x > Lx/2.0){abs_x = x - Lx/2.0;} else {abs_x = Lx/2.0 - x;}
	double ksi = 32.0*abs_x/Lx;
	if(ksi < 5.0){return 1.0;}
		else if(ksi < 7.0){return lambda0 + (1.0 - lambda0)*(7.0 - ksi)*(7.0 - ksi)*(ksi - 4.0)/4.0;}
			else if (ksi < 9.0){return lambda0;}
				else if (ksi < 11.0){return lambdam + (lambda0 - lambdam)*(11.0 - ksi)*(11.0 - ksi)*(ksi - 8.0)/4.0;}
					else {return lambdam;}
	return 1;
}

results external_field (double x, double &Lx)
{
	double abs_x;
	results ex_field_coeff;
	if (x > Lx/2.0){abs_x = x - Lx/2.0;} else {abs_x = Lx/2.0 - x;}
	double ksi = 32.0*abs_x/Lx;
	if(ksi < 5.0)
		{
			ex_field_coeff.energy = 0.0;
			ex_field_coeff.p_X = 0.0;
			ex_field_coeff.p_Y = 0.0;
		}
		else if(ksi > 7.0)
					{
						ex_field_coeff.energy = u_m;
						ex_field_coeff.p_X = 0.0;
						ex_field_coeff.p_Y = 0.0;
					}
					else
						{
							ex_field_coeff.energy = u_m*(1.0 - (7.0 - ksi)*(7.0 - ksi)*(ksi - 4.0)/4.0);
							ex_field_coeff.p_X = 12.0*u_m*(7.0 - ksi)*(ksi - 5.0)/Lx;
							ex_field_coeff.p_Y = 0.0;
						}
	return ex_field_coeff;
}

double weights_for_central_cell (double x, double &Lx)
{
  double abs_x;
  if (x > Lx/2.0){abs_x = x - Lx/2.0;} else {abs_x = Lx/2.0 - x;}
  double s = 32.0*abs_x/Lx - 4.0;
  if (s <= -1){return 1.0;}
    else if(s < 1.0){return (2.0 - 3.0*s + s*s*s)/4.0;}
  return 0;
}

// Region membership and field gradients are fixed while X and the fields
// stay unchanged. The energy in the damping term can change on every move.
struct FieldWeights
{
    bool gas, transition;
    double damping_gradient = 0;
    double external_gradient = 0;

    FieldWeights(double x, double lx)
    {
        const double ksi = 32.0 * abs(x - lx / 2.0) / lx;
        gas = ksi - 8.0 > 4.0;
        transition = ksi - 8.0 > -3.0 && ksi - 8.0 < 3.0;
        if (ksi >= 5.0 && ksi < 7.0)
        {
            damping_gradient = abs((1.0 - lambda0) * (ksi - 7.0) * (ksi - 5.0) * (24.0 / lx));
            external_gradient = (24.0 / lx) * u_m * (7.0 - ksi) * (ksi - 5.0);
        }
        else if (ksi >= 9.0 && ksi < 11.0)
        {
            damping_gradient = abs((lambda0 - lambdam) * (ksi - 11.0) * (ksi - 9.0) * (24.0 / lx));
        }
    }

    double damping_pressure(const state &p, double energy) const
    {
        if (damping_gradient == 0 || p.damping_coeff == 0) return 0;
        return -(energy - p.ex_field_coeff.energy) * damping_gradient / p.damping_coeff;
    }
};
