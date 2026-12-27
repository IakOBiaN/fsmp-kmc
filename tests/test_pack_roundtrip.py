#!/usr/bin/env python3
"""Round-trip test of tools/pack_forcefield.

Generates a small synthetic ASCII grid (120-deg periodic, exchange-symmetric),
packs it in several modes, and verifies every byte of the output against an
independent re-implementation of the packing rules: kcal/mol -> J/mol scaling,
molecule-exchange symmetrization, rotational folding, striding, float rounding.
Also checks that the tool refuses invalid inputs (bad fold period, truncated
file) and cleans up after itself.

Usage: test_pack_roundtrip.py <pack-binary> <workdir>
"""
import math
import os
import struct
import subprocess
import sys

PACK = os.path.abspath(sys.argv[1])
WORK = os.path.abspath(sys.argv[2])

MIN_DIST, DR, N_DIST = 5.0, 0.5, 4
DA, N_ANG = 30.0, 13  # angles 0..360 inclusive


def energy(r, t1, t2, asym):
    e = (1.0 / r) * math.cos(3 * math.radians(t1)) * math.cos(3 * math.radians(t2)) + 0.01 * r
    if asym:
        # small 360-periodic term that breaks the 120-deg symmetry: exercises the
        # averaging fold while staying below the default folding tolerance
        e += 0.001 * math.cos(math.radians(t1))
    return e


def write_ascii(path, asym, twofold=False, noisy_endpoint=False):
    """Write the grid and return the values exactly as the C tool will parse them."""
    grid = []  # grid[i][j][k], J/mol
    with open(path, "w") as f:
        for i in range(N_DIST):
            r = MIN_DIST + i * DR
            slab = []
            for j in range(N_ANG):
                row = []
                for k in range(N_ANG):
                    value = energy(r, j * DA, k * DA, asym)
                    if twofold:
                        value = math.cos(math.radians(2 * (j - k) * DA)) / r + 0.0001 * j
                    if noisy_endpoint and (j == N_ANG - 1 or k == N_ANG - 1):
                        # Deliberately exceed the fold tolerance on duplicate angles only.
                        value += 1.0
                    text = "%.12g" % value
                    f.write("%.6g %.6g %.6g %s\n" % (r, j * DA, k * DA, text))
                    row.append(float(text) * 4184.0)
                slab.append(row)
            grid.append(slab)
    return grid


def expected_payload(grid, fold_deg, stride):
    """Look up each term directly in the unmodified input grid."""
    da = DA * stride
    half, full = round(180.0 / da), round(360.0 / da)
    p = round(fold_deg / da)
    flat = []
    for s in grid[::stride]:
        for j in range(p + 1):
            for k in range(p + 1):
                # Use one summation order for both orientations, even in double.
                x, y = min((j % p, k % p), ((k + half) % p, (j + half) % p))
                total = 0.0
                for a in range(x, full, p):
                    for b in range(y, full, p):
                        ab = s[a * stride][b * stride]
                        ba = s[((b + half) % full) * stride][((a + half) % full) * stride]
                        total += max(ab, ba)
                flat.append(total / (full // p) ** 2)
    header = (len(grid[::stride]), p + 1, MIN_DIST, DR * stride, da, fold_deg)
    return header, flat


def read_bin(path):
    with open(path, "rb") as f:
        hdr = f.read(64)
        payload = f.read()
    magic, ver, dtype, nd, na = struct.unpack_from("<4sIIII", hdr, 0)
    min_d, dr, da, fold = struct.unpack_from("<dddd", hdr, 20)
    assert magic == b"FSMP", "bad magic %r" % magic
    assert ver == 2, "format version %d, expected 2" % ver
    count = len(payload) // (4 if dtype == 1 else 8)
    vals = struct.unpack("<%d%s" % (count, "f" if dtype == 1 else "d"), payload)
    return dtype, (nd, na, min_d, dr, da, fold), list(vals)


def run_pack(args):
    return subprocess.run([PACK] + args, cwd=WORK,
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode


def check_case(grid, src, name, use_float, fold_deg, stride):
    out = "toy_%s.bin" % name
    args = (["--float"] if use_float else []) \
        + (["--stride", str(stride)] if stride > 1 else []) \
        + [src, out] + ([str(fold_deg)] if fold_deg < 360 else [])
    rc = run_pack(args)
    assert rc == 0, "%s: pack failed (rc=%d)" % (name, rc)
    dtype, header, vals = read_bin(os.path.join(WORK, out))
    assert dtype == (1 if use_float else 0), "%s: dtype %d" % (name, dtype)
    exp_header, exp = expected_payload(grid, fold_deg, stride)
    got_geom = (header[0], header[1])
    assert (exp_header[0], exp_header[1]) == got_geom, \
        "%s: geometry %s vs expected %s" % (name, got_geom, exp_header[:2])
    for h, e, what in zip(header[2:], exp_header[2:], ("min_dist", "dr", "da", "fold")):
        assert abs(h - e) < 1e-12, "%s: header %s = %g, expected %g" % (name, what, h, e)
    if use_float:
        exp = [struct.unpack("<f", struct.pack("<f", v))[0] for v in exp]
    assert len(vals) == len(exp), "%s: %d values, expected %d" % (name, len(vals), len(exp))
    # Verify the physical invariants independently of the reference payload.
    n, half = header[1], round(180 / header[4])
    p = n - 1
    for start in range(0, len(vals), n * n):
        s = vals[start:start + n * n]
        assert s[:n] == s[-n:], name + ": first-angle seam"
        assert s[::n] == s[p::n], name + ": second-angle seam"
        for j in range(p):
            for k in range(p):
                partner = ((k + half) % p) * n + (j + half) % p
                assert s[j * n + k] == s[partner], (name, start, j, k)
    bad = sum(1 for a, b in zip(vals, exp) if a != b)
    assert bad == 0, "%s: %d/%d payload values differ" % (name, bad, len(exp))
    print("OK  %-14s dtype=%-6s n_dist=%d n_ang=%d fold=%g stride=%d"
          % (name, "float" if use_float else "double",
             header[0], header[1], header[5], stride))


def main():
    os.makedirs(WORK, exist_ok=True)
    grid = write_ascii(os.path.join(WORK, "toy.dat"), False)
    asym = write_ascii(os.path.join(WORK, "toy_asym.dat"), True)

    check_case(grid, "toy.dat", "d",       False, 360, 1)
    check_case(grid, "toy.dat", "f",       True,  360, 1)
    check_case(grid, "toy.dat", "d_fold",  False, 120, 1)
    check_case(grid, "toy.dat", "f_fold",  True,  120, 1)
    check_case(grid, "toy.dat", "d_s2",    False, 360, 2)
    check_case(grid, "toy.dat", "f_fold_s2", True, 120, 2)

    # symmetric molecule, slightly asymmetric potential: the fold must store the
    # AVERAGE of the periods, not the first period
    check_case(asym, "toy_asym.dat", "asym_d_fold",    False, 120, 1)
    check_case(asym, "toy_asym.dat", "asym_f_fold_s2", True,  120, 2)

    for period in (120, 180, 360):
        noisy = write_ascii(os.path.join(WORK, "noisy.dat"), True,
                            twofold=(period == 180), noisy_endpoint=True)
        for use_float in (False, True):
            name = "seam_%d_%s" % (period, "f" if use_float else "d")
            check_case(noisy, "noisy.dat", name, use_float, period, 1)
        if period == 120:
            check_case(noisy, "noisy.dat", "seam_stride", False, period, 2)

    # Every fourth angle would give 0, 120, 240, 360 and no exchange partner at 180.
    rc = run_pack(["--stride", "4", "toy.dat", "odd.bin"])
    assert rc != 0 and not os.path.exists(os.path.join(WORK, "odd.bin"))
    print("OK  refused a grid missing the 180-degree partner")

    # the toy grid is 120-deg periodic but NOT 180-deg periodic: folding at 180
    # must be refused with the default tolerance, and no output may be left over
    rc = run_pack(["toy.dat", "toy_bad.bin", "180"])
    assert rc != 0, "fold at 180 deg unexpectedly succeeded"
    assert not os.path.exists(os.path.join(WORK, "toy_bad.bin")), "toy_bad.bin left behind"
    print("OK  refused a fold period the data does not have")

    with open(os.path.join(WORK, "toy.dat")) as f:
        lines = f.readlines()

    # A finite double can overflow on conversion. Check the precision actually written.
    with open(os.path.join(WORK, "overflow.dat"), "w") as f:
        f.write("5 0 0 1e40\n")
        f.writelines(lines[1:])
    rc = run_pack(["--float", "overflow.dat", "overflow.bin"])
    assert rc != 0 and not os.path.exists(os.path.join(WORK, "overflow.bin"))
    print("OK  refused a non-finite packed value")

    # Reject an incomplete final layer.
    with open(os.path.join(WORK, "toy_trunc.dat"), "w") as f:
        f.writelines(lines[: len(lines) - 5])
    rc = run_pack(["toy_trunc.dat", "toy_trunc.bin"])
    assert rc != 0, "truncated input unexpectedly packed"
    assert not os.path.exists(os.path.join(WORK, "toy_trunc.bin")), "toy_trunc.bin left behind"
    print("OK  refused a truncated input")

    print("pack_forcefield round-trip: all cases passed")


if __name__ == "__main__":
    main()
