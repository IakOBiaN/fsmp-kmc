#pragma once
#include <algorithm>
#include <cstdint>

// Each cell has a bit per molecule in its own or an adjacent periodic cell.
// Only the pair routines decide which images actually interact.
class NeighborGrid
{
    using Word = std::uint64_t;
    int nx, ny, words;
    double lx, ly;
    vector<Word> masks;

    static int cell_count(double length, double cutoff)
    {
        // Leave room for rounding at cell boundaries, including r == cutoff.
        // With at most three cells the two neighbors already cover the axis.
        const double width = cutoff + 8 * DBL_EPSILON * length;
        // Cap each dimension before converting to int so nx * ny fits too.
        const int count = int(min(4096.0, length / width));
        return count > 3 ? count : 1;
    }

    static int cell_index(double x, double length, int count)
    {
        if (count == 1) return 0;
        if (x < 0 || x >= length) x -= floor(x / length) * length;
        return min(count - 1, max(0, int(x * count / length)));
    }

    int cell(const state &p) const
    {
        // Both check_HC and energies_and_forces skip zero damping. The
        // final, always empty mask also handles moves into or out of the gas.
        if (p.damping_coeff == 0) return nx * ny;
        return cell_index(p.x, lx, nx) + nx * cell_index(p.y, ly, ny);
    }

    void set_member(int id, int index, bool present)
    {
        if (index == nx * ny) return;
        const int x = index % nx, y = index / nx;
        const int rx = nx > 1 ? 1 : 0, ry = ny > 1 ? 1 : 0;
        const Word bit = Word(1) << (id % 64);
        for (int j = -ry; j <= ry; ++j)
            for (int i = -rx; i <= rx; ++i)
            {
                const int neighbor = (x + i + nx) % nx + nx * ((y + j + ny) % ny);
                Word &mask = masks[size_t(neighbor) * words + id / 64];
                if (present) mask |= bit;
                else mask &= ~bit;
            }
    }

public:
    NeighborGrid(const vector<state> &positions, int n, double Lx, double Ly, double cutoff)
    {
        rebuild(positions, n, Lx, Ly, cutoff);
    }

    void rebuild(const vector<state> &positions, int n, double Lx, double Ly, double cutoff)
    {
        lx = Lx;
        ly = Ly;
        words = max(1, int((size_t(n) + 63) / 64));
        nx = cell_count(lx, cutoff);
        ny = cell_count(ly, cutoff);
        // Limit auxiliary storage for very large or sparse boxes. Coarser
        // cells only add candidates, so falling back to strips is safe.
        const size_t max_cells = 64 * 1024 * 1024 / sizeof(Word) / words;
        if (size_t(nx) * ny > max_cells) ny = 1;
        if (size_t(nx) > max_cells) nx = 1;
        masks.assign(size_t(nx * ny + 1) * words, 0);
        for (int i = 0; i < n; ++i) set_member(i, cell(positions[i]), true);
    }

    void move(int id, const state &from, const state &to)
    {
        const int old_cell = cell(from), new_cell = cell(to);
        if (old_cell == new_cell) return;
        set_member(id, old_cell, false);
        set_member(id, new_cell, true);
    }

    // Visit the union once, in ascending molecule order. This preserves the
    // original floating-point sums and early exits without sorting a list.
    struct Candidates
    {
        const Word *a, *b;
        int count;

        struct Iterator
        {
            const Word *a, *b;
            int count, next;
            Word bits;

            void seek()
            {
                while (!bits && next < count)
                {
                    bits = a[next] | b[next];
                    ++next;
                }
            }
            int operator*() const
            {
#if defined(__GNUC__) || defined(__clang__)
                return (next - 1) * 64 + __builtin_ctzll(bits);
#else
                int id = (next - 1) * 64;
                for (Word w = bits; !(w & 1); w >>= 1) ++id;
                return id;
#endif
            }
            void operator++()
            {
                bits &= bits - 1; // clear the lowest set bit
                seek();
            }
            bool operator!=(const Iterator &other) const
            {
                return next != other.next || bits != other.bits;
            }
        };

        Iterator begin() const
        {
            Iterator it{a, b, count, 0, 0};
            it.seek();
            return it;
        }
        Iterator end() const { return {a, b, count, count, 0}; }
    };

    Candidates query(const state &a, const state &b) const
    {
        return {masks.data() + size_t(cell(a)) * words,
                masks.data() + size_t(cell(b)) * words, words};
    }

    Candidates query(const state &p) const { return query(p, p); }
};
