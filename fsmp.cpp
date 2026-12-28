// FSMP-kMC entry point. Build once, run with a parameter file:
//
//   make
//   ./fsmp.out configs/tma_acid_hcp.txt
//
// All simulation parameters are read at run time by read_parameters.h; the
// files in configs/ are ready-to-run examples and document every key. Paths
// inside a parameter file are relative to the directory the program is started
// from, and all output files are written there too.
#include "includes.h"

// Simulation parameters (filled from the parameter file; the zero/empty values
// here are placeholders, the parser enforces that required keys are present)
double temp_from = 0, temp_to = 0, temp_step = 0;      // crystal temperature loop, K
double um_from = 0, um_to = 0, um_step = 0;            // external field loop, J/mol
double temperature_in_transition_zone = 0;             // K
double lambdam = 0;
int nSteps = 0;                                        // total MCS
int nStepsEq = 0;                                      // MCS for relaxation
bool constant_pressure = false;
double constant_pressure_value = 0;
bool kMC = true;
bool optimize_only = false;                             // stop after the unit cell optimization (structure = calculate)
bool stabilization_mask = false;                        // lattice-well mask keeping metastable structures intact
double mask_free_radius = 3.0;                          // A; no penalty within this distance of a lattice site
double mask_ramp_width = 2.0;                           // A; smooth rise of the penalty
double mask_penalty = 25000.0;                          // J/mol; penalty plateau far from the sites
string p_name;                                         // numerical potential (binary v2)
bool shifted_force = false;                            // legacy cutoff across the whole table
double switch_percent = 25;                            // final fraction of the radial range, in percent
string structure_name;                                 // path to a .cell file, or "calculate"
string sigma_mode;                                     // reference area: manual | min_dist | molecule_area
double sigma_manual = 0;                               // sigma in A (used with sigma_mode = manual)
int uc_in_x = 0, uc_in_y = 0;                          // unit cells along x and y
double free_space = 0;                                 // fraction of free space in the elongated cell
string molecule_model_file;                            // atomistic model for visualization (xyz, see samples/models/)
double delta = 0;                                      // maximal MC shift, A
double delta_angle = 0;                                // maximal MC rotation, deg
bool widom_test_index = false;
string unit_cell_name;                                 // xyz animation of the cell optimization
string xyz_name;                                       // xyz trajectory
string statistics_name;                                // optional; default is built below
vector<double> unit_cell_params;                       // the cell file, or the unit_cell key with "calculate"

#include "cell_file.h"
#include "read_parameters.h"

stringstream name_of_file_for_statistics;

static string structure_label()
{
	size_t slash = structure_name.find_last_of("/\\");
	string base = (slash == string::npos) ? structure_name : structure_name.substr(slash + 1);
	size_t dot = base.find_last_of('.');
	if (dot != string::npos && dot > 0) { base = base.substr(0, dot); }
	return base;
}

void complex_names()
{
	if (statistics_name.empty())
	{
		// unique_output_name in main shifts the name if the file already exists
		name_of_file_for_statistics << "2_statistics_" << structure_label() << ".dat";
	}
	else
	{
		name_of_file_for_statistics << statistics_name;
	}
}

void calculate_unit_cell_params()
{
	// unit_cell_params is already filled by the parser (the unit_cell key);
	// its presence and shape were validated there.
}

const char * potential_name = 0;   // set in main once p_name is known

#include "program_body.cpp"
