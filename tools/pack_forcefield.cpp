// pack_forcefield: convert a legacy ASCII forcefield into the compact binary format.
//
// Legacy files store one grid point per line as four ASCII numbers
//     r(A)   angle1(deg)   angle2(deg)   energy(kcal/mol)
// on a regular grid (r slowest, angle1 next, angle2 fastest). The coordinates are
// redundant, so the binary keeps only the energy values (J/mol) in grid order behind a
// 64-byte header that records the geometry. The run time reads this format; ASCII is no
// longer read at run time. Use this tool once to convert a downloaded or self-generated
// potential.
//
// Energies are scaled kcal/mol -> J/mol (x4184), and the
// molecule-exchange symmetry U(r,t1,t2) = U(r,t2+180,t1+180) is enforced (max of the two
// partners). The last angle duplicates zero for interpolation. Only unique
// angles participate in exchange and folding.
//
// Optional rotational folding: pass a period in degrees (e.g. 120 for the C3 trimesic
// acid, 180 for a C2 molecule) to store a single angular period. The stored period is
// the AVERAGE over all symmetric periods: when the molecule is symmetric but the
// numerical potential is slightly not (e.g. TPA), the deviation is split evenly between
// the periods instead of keeping the first period as is; for an exactly periodic grid
// the average changes nothing. Periodicity is checked only in the physical region
// (where the energy is below the runtime hard-core cap at T_ref; above it all values
// fold losslessly to the cap), and the tool refuses to fold if the physical deviation
// exceeds the tolerance. With no period (or 360) the grid is stored in full, and the
// tool reports what a 120 / 180 deg fold would cost.
//
// Streams one distance slab (n_ang x n_ang) at a time, so it converts arbitrarily large
// grids in O(n_ang^2) memory.
//
// --float stores the energies as 32-bit floats (half the file size). The absolute
// rounding error in the physical region (|E| ~ 1e5 J/mol) is ~0.01 J/mol, far below
// kT; the run time still works in double internally.
//
// --stride N keeps every N-th grid point along the distance and both angles: a
// coarse copy for regression tests, NOT for production runs. N must divide the
// angular grid so that the 180-deg exchange symmetry stays exact on the new step.
//
// Usage:  pack_forcefield [--float] [--stride N] <input.dat> <output.bin> [fold_deg] [tol_Jmol] [T_ref_K]
// Build:  clang++ -O3 tools/pack_forcefield.cpp -o pack
//
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <vector>

static const char     MAGIC[4]       = {'F', 'S', 'M', 'P'};
static const uint32_t FORMAT_VERSION = 2;
static const int      HEADER_BYTES   = 64;
static const double   E_INF          = 75.0;         // hard-core cap, in units of kT
static const double   R              = 8.314462618;  // gas constant, J/(mol K)

// Largest deviation between points one period (p steps) apart, along both angular axes of
// a slab, counting only pairs where at least one partner is below thr (the physical
// region: pairs where both are above the runtime cap fold losslessly). -1 if p is invalid.
static double slab_period_dev(const std::vector<double>& s, int n_ang, int p, double thr) {
    const int full = n_ang - 1;
    if (p <= 0 || p >= full) return -1.0;
    double maxd = 0.0;
    for (int j = 0; j < full; ++j)
        for (int k = 0; k < full; ++k) {
            double v = s[(size_t)j * n_ang + k];
            double a = s[(size_t)((j + p) % full) * n_ang + k];
            double b = s[(size_t)j * n_ang + (k + p) % full];
            if ((v < thr || a < thr) && fabs(v - a) > maxd) maxd = fabs(v - a);
            if ((v < thr || b < thr) && fabs(v - b) > maxd) maxd = fabs(v - b);
        }
    return maxd;
}

// Each exchange pair shares one maximum, including when the raw 360-degree
// samples differ from the zero-degree samples.
static void symmetrize(std::vector<double>& s, int full) {
    const int n = full + 1, half = full / 2;
    for (int j = 0; j < full; ++j)
        for (int k = 0; k < full; ++k) {
            size_t i = (size_t)j * n + k;
            size_t partner = (size_t)((k + half) % full) * n + (j + half) % full;
            if (i < partner) s[i] = s[partner] = (s[i] > s[partner]) ? s[i] : s[partner];
        }
}

static void fold_slab(const std::vector<double>& s, int full, int p, std::vector<double>& out) {
    const int copies = full / p, half = full / 2;
    for (int j = 0; j < p; ++j)
        for (int k = 0; k < p; ++k) {
            size_t i = (size_t)j * (p + 1) + k;
            size_t partner = (size_t)((k + half) % p) * (p + 1) + (j + half) % p;
            // Both averages contain the same terms in a different order.
            // Sum once so roundoff cannot break exchange symmetry in double.
            if (i > partner) continue;
            double sum = 0.0;
            for (int a = j; a < full; a += p)
                for (int b = k; b < full; b += p)
                    sum += s[(size_t)a * (full + 1) + b];
            out[i] = out[partner] = sum / ((double)copies * copies);
        }
}

// Restore the endpoint along both axes, including the corner.
static void close_period(std::vector<double>& s, int p) {
    const int n = p + 1;
    for (int j = 0; j < p; ++j) s[(size_t)j * n + p] = s[(size_t)j * n];
    for (int k = 0; k <= p; ++k) s[(size_t)p * n + k] = s[k];
}

template<class T>
static bool write_slab(FILE* file, const std::vector<T>& s, int n, int half, long layer) {
    // Check the actual output precision. Both copies of a boundary point
    // must match the same unique exchange partner.
    const int p = n - 1;
    for (int j = 0; j < n; ++j)
        for (int k = 0; k < n; ++k) {
            const T v = s[(size_t)j * n + k];
            const int u = (k + half) % p, w = (j + half) % p;
            if (!std::isfinite(v) || v != s[(size_t)u * n + w]) {
                fprintf(stderr, "slab %ld: invalid energy or broken exchange symmetry at (%d,%d) and (%d,%d)\n",
                        layer, j, k, u, w);
                return false;
            }
        }
    if (fwrite(s.data(), sizeof(T), s.size(), file) == s.size()) return true;
    fprintf(stderr, "cannot write slab %ld\n", layer);
    return false;
}

int main(int argc, char** argv) {
    bool use_float = false;
    int  stride    = 1;
    const char* pos[5] = {0, 0, 0, 0, 0};
    int npos = 0;
    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--float") == 0) { use_float = true; continue; }
        if (strcmp(argv[i], "--stride") == 0 && i + 1 < argc) { stride = atoi(argv[++i]); continue; }
        if (npos < 5) pos[npos++] = argv[i];
    }
    if (npos < 2 || stride < 1) { fprintf(stderr, "usage: %s [--float] [--stride N] <input.dat> <output.bin> [fold_deg] [tol_Jmol] [T_ref_K]\n", argv[0]); return 2; }
    const char* in_path  = pos[0];
    const char* out_path = pos[1];
    double      fold_deg = (npos > 2) ? atof(pos[2]) : 360.0;
    double      fold_tol = (npos > 3) ? atof(pos[3]) : 100.0;   // max physical |dU|, J/mol
    double      T_ref    = (npos > 4) ? atof(pos[4]) : 1000.0;  // reference temperature, K
    double      thr      = E_INF * R * T_ref;                    // runtime cap at T_ref, J/mol

    FILE* fin = fopen(in_path, "r");
    if (!fin) { fprintf(stderr, "cannot open %s\n", in_path); return 1; }

    // --- detect geometry from the first distance block (reads one block, not the file) ---
    double first_dist = 0, prev_a1 = 0, da = 0, dr = 0, r, a1, a2, e;
    bool have_da = false; long block_lines = 1;
    if (fscanf(fin, "%lf %lf %lf %lf", &r, &a1, &a2, &e) != 4) { fprintf(stderr, "empty input\n"); return 1; }
    if (a1 != 0.0 || a2 != 0.0) { fprintf(stderr, "both angular axes must start at zero\n"); return 1; }
    first_dist = r; prev_a1 = a1;
    while (fscanf(fin, "%lf %lf %lf %lf", &r, &a1, &a2, &e) == 4) {
        if (r != first_dist) { dr = r - first_dist; break; }
        if (!have_da && a1 != prev_a1) { da = a1 - prev_a1; have_da = true; }
        prev_a1 = a1; ++block_lines;
    }
    long n_ang_l = (long)llround(sqrt((double)block_lines));
    if (n_ang_l * n_ang_l != block_lines) { fprintf(stderr, "first block (%ld lines) is not a perfect square\n", block_lines); return 1; }
    if (!have_da || dr == 0) { fprintf(stderr, "could not detect da/dr\n"); return 1; }
    int n_ang = (int)n_ang_l;
    int    n_in  = n_ang;   // input slab width; n_ang/da/dr below describe the (possibly strided) output
    if (stride > 1) {
        if ((n_ang - 1) % stride != 0) { fprintf(stderr, "stride %d does not divide the angular grid (n_ang-1 = %d)\n", stride, n_ang - 1); return 1; }
        n_ang = (n_ang - 1) / stride + 1;
        da *= stride;
        dr *= stride;
    }
    const int full = n_ang - 1, half = full / 2;
    if (full % 2 || !std::isfinite(da) || fabs(full * da - 360.0) > 1e-9) {
        fprintf(stderr, "angular grid must span 0..360 and include 180 degrees (stride %d, da %.9g)\n", stride, da);
        return 1;
    }

    int    fold_p = 0, out_n_ang = n_ang; double out_fold = 360.0;
    bool   do_fold = (fold_deg < 359.999);
    if (do_fold) {
        fold_p = (int)llround(fold_deg / da);
        if (fold_p <= 0 || fabs(fold_p * da - fold_deg) > 1e-9) { fprintf(stderr, "fold_deg not a multiple of da=%.4f\n", da); return 1; }
        if (fold_p >= full || full % fold_p != 0) { fprintf(stderr, "fold_deg must divide 360\n"); return 1; }
        out_n_ang = fold_p + 1; out_fold = fold_deg;
    }

    // --- write a placeholder header (n_dist is patched once we have counted slabs) ---
    FILE* fout = fopen(out_path, "wb");
    if (!fout) { fprintf(stderr, "cannot open %s\n", out_path); return 1; }
    uint32_t dtype = use_float ? 1u : 0u, nd0 = 0, na = (uint32_t)out_n_ang;
    long hb = 0;
    hb += fwrite(MAGIC, 1, 4, fout);
    hb += fwrite(&FORMAT_VERSION, 4, 1, fout) * 4;
    hb += fwrite(&dtype, 4, 1, fout) * 4;
    long off_n_dist = hb;
    hb += fwrite(&nd0, 4, 1, fout) * 4;
    hb += fwrite(&na, 4, 1, fout) * 4;
    hb += fwrite(&first_dist, 8, 1, fout) * 8;
    hb += fwrite(&dr, 8, 1, fout) * 8;
    hb += fwrite(&da, 8, 1, fout) * 8;
    hb += fwrite(&out_fold, 8, 1, fout) * 8;
    char pad[HEADER_BYTES] = {0};
    fwrite(pad, 1, HEADER_BYTES - hb, fout);

    // --- stream every slab from the start of the file ---
    rewind(fin);
    size_t sn_in = (size_t)n_in * n_in;
    size_t sn    = (size_t)n_ang * n_ang;
    std::vector<double> slab_in(sn_in), slab_s, out;
    std::vector<float> f32;
    if (stride > 1) slab_s.resize(sn);
    std::vector<double>& slab = (stride > 1) ? slab_s : slab_in;
    if (do_fold) out.resize((size_t)out_n_ang * out_n_ang);
    int p120 = (int)llround(120.0 / da), p180 = (int)llround(180.0 / da);
    double dev120 = 0, dev180 = 0, devfold = 0;
    long n_dist = 0, slab_idx = 0;
    while (true) {
        size_t got = 0;
        for (; got < sn_in; ++got) {
            if (fscanf(fin, "%lf %lf %lf %lf", &r, &a1, &a2, &e) != 4) break;
            slab_in[got] = e * 4184.0;
        }
        if (got == 0) break;                            // clean end of file
        if (got != sn_in) { fprintf(stderr, "truncated slab %ld (%zu/%zu lines)\n", slab_idx, got, sn_in); fclose(fout); remove(out_path); return 1; }
        if (slab_idx++ % stride) continue;
        if (stride > 1)
            for (int j = 0; j < n_ang; ++j)
                for (int k = 0; k < n_ang; ++k)
                    slab_s[(size_t)j * n_ang + k] = slab_in[(size_t)j * stride * n_in + (size_t)k * stride];

        symmetrize(slab, full);

        double d1 = slab_period_dev(slab, n_ang, p120, thr); if (d1 > dev120) dev120 = d1;
        double d2 = slab_period_dev(slab, n_ang, p180, thr); if (d2 > dev180) dev180 = d2;

        if (do_fold) {
            double df = slab_period_dev(slab, n_ang, fold_p, thr); if (df > devfold) devfold = df;
            if (df > fold_tol) { fprintf(stderr, "slab %ld: physical periodicity error %.6g J/mol > tol %.6g at %.0f deg; refusing to fold (raise the tolerance to force)\n", n_dist, df, fold_tol, fold_deg); fclose(fout); remove(out_path); return 1; }
            fold_slab(slab, full, fold_p, out);
        }
        auto& packed = do_fold ? out : slab;
        close_period(packed, out_n_ang - 1);
        if (use_float) f32.assign(packed.begin(), packed.end());
        bool ok = use_float ? write_slab(fout, f32, out_n_ang, half, n_dist)
                            : write_slab(fout, packed, out_n_ang, half, n_dist);
        if (!ok) {
            fclose(fin); fclose(fout); remove(out_path); return 1;
        }
        ++n_dist;
    }
    fclose(fin);
    if (n_dist == 0) { fprintf(stderr, "no slabs written\n"); fclose(fout); remove(out_path); return 1; }

    fseek(fout, off_n_dist, SEEK_SET);
    uint32_t nd = (uint32_t)n_dist;
    fwrite(&nd, 4, 1, fout);
    fclose(fout);

    double max_dist = first_dist + (n_dist - 1) * dr;
    printf("packed %s\n", out_path);
    printf("  n_dist=%ld n_ang=%d -> out_n_ang=%d  r=[%.4f, %.4f] dr=%.5f da=%.4f fold=%.0f stride=%d\n",
           n_dist, n_ang, out_n_ang, first_dist, max_dist, dr, da, out_fold, stride);
    printf("  physical periodicity (cap at %.0f K = %.4g J/mol): 120 deg = %.4g J/mol, 180 deg = %.4g J/mol\n",
           T_ref, thr, dev120, dev180);
    if (do_fold) printf("  folded at %.0f deg, physical |dU| = %.4g J/mol (tol %.4g)\n", fold_deg, devfold, fold_tol);
    size_t vbytes = use_float ? 4 : 8;
    double mb = (double)(HEADER_BYTES + (size_t)n_dist * out_n_ang * out_n_ang * vbytes) / (1024.0 * 1024.0);
    printf("  size: %.1f MB (dtype=%s)\n", mb, use_float ? "float" : "double");
    return 0;
}
