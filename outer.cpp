#include <immintrin.h>
#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

using std::vector;
using Heights = std::array<int, 8>;

struct Point {
    int x;
    int y;
};

bool precedes(const Point& p, const Point& q) {
    return p.x < q.x && p.y <= q.y;
}

void round_down() {
    _MM_SET_ROUNDING_MODE(_MM_ROUND_DOWN);
}

struct Square {
    int side;
    vector<vector<vector<int>>> required;

    explicit Square(int s) : side(s) {
        vector<vector<Point>> line(side);
        for (int j = 0; j < side; j++)
            for (int i = 0; i < side; i++) {
                int a = 2 * i - (side - 1);
                int b = 2 * j - (side - 1);
                line[j].push_back({2 * a - b, a + 2 * b});
            }
        required.assign(side, vector<vector<int>>(side));
        for (int i = 0; i < side; i++)
            for (int j = 0; j < side; j++) {
                required[i][j].assign(side + 1, 0);
                for (int r = 1; r <= side; r++)
                    for (const Point& p : line[i])
                        if (precedes(p, line[j][r - 1])) required[i][j][r]++;
            }
    }
};

const int MARKS = 128;

struct Profile {
    int chain;
    vector<vector<double>> mean;
    vector<vector<double>> spread;
};

struct Layer {
    int level = 0;
    int exponent = 0;
    Heights low{};
    Heights high{};
    std::array<size_t, 8> stride{};
    size_t cells = 0;
    vector<double> value;
};

struct Count {
    double mantissa;
    int exponent;
};

double logarithm(const Count& e) {
    return std::log(e.mantissa) + e.exponent * std::log(2.0);
}

struct Counter {
    const Square& square;
    int side;
    int chain;
    int top;
    int total;
    double width;
    const vector<Profile>& guides;

    Counter(const Square& s, int length, double sigmas, const vector<Profile>& profiles)
        : square(s), side(s.side), chain(length), top(s.side * length), total(s.side * s.side * length), width(sigmas), guides(profiles) {}

    int blocks(int height) const {
        return (height + chain - 1) / chain;
    }

    double expected(const Profile& guide, double place, int j) const {
        int i = std::min(MARKS - 1, (int)place);
        double f = place - i;
        return (1 - f) * guide.mean[i][j] + f * guide.mean[i + 1][j];
    }

    void prepare(Layer& layer, int level) const {
        layer.level = level;
        for (int j = 0; j < side; j++) {
            layer.low[j] = 0;
            layer.high[j] = top;
            if (guides.empty()) continue;
            const Profile& guide = guides.back();
            double place = (double)level / total * MARKS;
            double root = std::sqrt((double)chain);
            double guide_root = std::sqrt((double)guide.chain);
            double centre = expected(guide, place, j) * chain / guide.chain;
            if (guides.size() > 1) {
                const Profile& before = guides[guides.size() - 2];
                double before_root = std::sqrt((double)before.chain);
                double one = expected(before, place, j) / before_root;
                double two = expected(guide, place, j) / guide_root;
                double slope = (two - one) / (guide_root - before_root);
                centre = root * (slope * root + one - slope * before_root);
            }
            int i = std::min(MARKS - 1, (int)place);
            double spread = std::max(guide.spread[i][j], guide.spread[i + 1][j]) * root / guide_root;
            layer.low[j] = std::max(0, (int)std::floor(centre - width * spread - 3));
            layer.high[j] = std::min(top, (int)std::ceil(centre + width * spread + 3));
        }
        layer.cells = 1;
        for (int j = side - 2; j >= 0; j--) {
            layer.stride[j] = layer.cells;
            layer.cells *= layer.high[j] - layer.low[j] + 1;
        }
        if (layer.value.size() < layer.cells) layer.value.resize(layer.cells);
    }

    Layer first() const {
        Layer layer;
        prepare(layer, 0);
        std::fill(layer.value.begin(), layer.value.end(), 0.0);
        layer.value[0] = 1;
        return layer;
    }

    bool agree(int i, int height, int j, int other) const {
        return height >= chain * square.required[i][j][blocks(other)] && other >= chain * square.required[j][i][blocks(height)];
    }

    int highest(int i, int j, int height) const {
        int r = side;
        while (chain * square.required[i][j][r] > height) r--;
        return chain * r;
    }

    double fill_row(const Layer& old, const Layer& now, size_t r, size_t length, double* row) const {
        int x = side - 2;
        int z = side - 1;
        std::fill(row, row + length, 0.0);
        Heights h{};
        size_t rest = r;
        int used = 0;
        for (int j = x - 1; j >= 0; j--) {
            int size = now.high[j] - now.low[j] + 1;
            h[j] = now.low[j] + rest % size;
            rest /= size;
            used += h[j];
        }
        for (int i = 0; i < x; i++)
            for (int j = i + 1; j < x; j++)
                if (!agree(i, h[i], j, h[j])) return 0;

        int left = now.level - used;
        int from = now.low[x];
        int to = now.high[x];
        int z_from = now.low[z];
        int z_to = now.high[z];
        for (int j = 0; j < x; j++) {
            from = std::max(from, chain * square.required[x][j][blocks(h[j])]);
            to = std::min(to, highest(j, x, h[j]));
            z_from = std::max(z_from, chain * square.required[z][j][blocks(h[j])]);
            z_to = std::min(z_to, highest(j, z, h[j]));
        }
        from = std::max(from, left - z_to);
        to = std::min(to, left - z_from);
        while (from <= to && from < chain * square.required[x][z][blocks(left - from)]) from++;
        while (from <= to && left - to < chain * square.required[z][x][blocks(to)]) to--;
        if (from > to) return 0;

        double* target = row - now.low[x];
        for (int lowered = 0; lowered < side; lowered++) {
            int shift = lowered == x ? 1 : 0;
            if (lowered < x) h[lowered]--;
            bool inside = true;
            size_t place = 0;
            for (int i = 0; i < x; i++) {
                if (h[i] < old.low[i] || h[i] > old.high[i]) inside = false;
                place += (h[i] - old.low[i]) * old.stride[i];
            }
            if (inside) {
                int begin = std::max(from, old.low[x] + shift);
                int end = std::min(to, old.high[x] + shift);
                const double* source = old.value.data() + place - old.low[x] - shift;
                for (int v = begin; v <= end; v++) target[v] += source[v];
            }
            if (lowered < x) h[lowered]++;
        }
        double largest = 0;
        for (int v = from; v <= to; v++) largest = std::max(largest, target[v]);
        return largest;
    }

    void step(const Layer& old, Layer& now) const {
        prepare(now, old.level + 1);
        size_t length = now.high[side - 2] - now.low[side - 2] + 1;
        size_t rows = now.cells / length;
        double largest = 0;
#pragma omp parallel reduction(max : largest)
        {
            round_down();
#pragma omp for schedule(static)
            for (size_t r = 0; r < rows; r++) largest = std::max(largest, fill_row(old, now, r, length, now.value.data() + r * length));
        }
        now.exponent = old.exponent;
        if (largest < 1e200) return;
#pragma omp parallel
        {
            round_down();
#pragma omp for
            for (size_t i = 0; i < now.cells; i++) now.value[i] *= 0x1p-600;
        }
        now.exponent += 600;
    }

    Count join(const Layer& one, const Layer& two, vector<double>& mean, vector<double>& spread) const {
        double largest_one = *std::max_element(one.value.begin(), one.value.begin() + one.cells);
        double largest_two = *std::max_element(two.value.begin(), two.value.begin() + two.cells);
        int size_one = std::ilogb(largest_one);
        int size_two = std::ilogb(largest_two);
        double factor_one = std::ldexp(1.0, -size_one);
        double factor_two = std::ldexp(1.0, -size_two);
        const size_t parts = 4096;
        vector<vector<double>> sums(parts, vector<double>(1 + 2 * side, 0.0));
#pragma omp parallel
        {
            round_down();
#pragma omp for schedule(dynamic, 1)
            for (size_t part = 0; part < parts; part++) {
                size_t end = one.cells * (part + 1) / parts;
                for (size_t cell = one.cells * part / parts; cell < end; cell++) {
                    if (one.value[cell] == 0) continue;
                    Heights h{};
                    size_t rest = cell;
                    int used = 0;
                    for (int j = side - 2; j >= 0; j--) {
                        int size = one.high[j] - one.low[j] + 1;
                        h[j] = one.low[j] + rest % size;
                        rest /= size;
                        used += h[j];
                    }
                    h[side - 1] = one.level - used;
                    bool inside = true;
                    size_t place = 0;
                    for (int j = 0; j < side; j++) {
                        int image = top - h[side - 1 - j];
                        if (image < two.low[j] || image > two.high[j]) inside = false;
                        if (j < side - 1) place += (image - two.low[j]) * two.stride[j];
                    }
                    if (!inside) continue;
                    double weight = (one.value[cell] * factor_one) * (two.value[place] * factor_two);
                    sums[part][0] += weight;
                    for (int j = 0; j < side; j++) {
                        sums[part][1 + j] += weight * h[j];
                        sums[part][1 + side + j] += weight * h[j] * h[j];
                    }
                }
            }
        }
        unsigned mode = _mm_getcsr();
        round_down();
        vector<double> sum(1 + 2 * side, 0.0);
        for (const vector<double>& part : sums)
            for (int k = 0; k <= 2 * side; k++) sum[k] += part[k];
        _mm_setcsr(mode);
        mean.resize(side);
        spread.resize(side);
        for (int j = 0; j < side; j++) {
            mean[j] = sum[1 + j] / sum[0];
            spread[j] = std::sqrt(std::max(0.0, sum[1 + side + j] / sum[0] - mean[j] * mean[j]));
        }
        return {sum[0], size_one + size_two + one.exponent + two.exponent};
    }

    Count count() const {
        Layer old = first();
        Layer now;
        while (old.level < total / 2) {
            step(old, now);
            std::swap(old, now);
        }
        vector<double> mean;
        vector<double> spread;
        if (total % 2 == 0) return join(old, old, mean, spread);
        step(old, now);
        return join(old, now, mean, spread);
    }

    Profile profile() const {
        vector<int> marks(MARKS + 1);
        for (int i = 0; i <= MARKS / 2; i++) {
            marks[i] = total * i / MARKS;
            marks[MARKS - i] = total - marks[i];
        }
        vector<Layer> kept(MARKS + 1);
        Layer old = first();
        Layer now;
        for (int level = 0; level <= total; level++) {
            if (level > 0) {
                step(old, now);
                std::swap(old, now);
            }
            for (int i = 0; i <= MARKS; i++) {
                if (marks[i] != level) continue;
                kept[i] = old;
                kept[i].value.resize(old.cells);
                kept[i].value.shrink_to_fit();
            }
        }
        Profile out;
        out.chain = chain;
        out.mean.resize(MARKS + 1);
        out.spread.resize(MARKS + 1);
        for (int i = 0; i <= MARKS; i++) {
            join(kept[i], kept[MARKS - i], out.mean[i], out.spread[i]);
            for (double& v : out.mean[i]) v *= (double)total * i / MARKS / std::max(1, marks[i]);
        }
        return out;
    }
};

int main(int argc, char** argv) {
    Square square(std::atoi(argv[1]));
    double width = std::atof(argv[2]);
    vector<Profile> guides;
    vector<Profile> none;
    if (width > 0)
        for (int chain : {4, 16, 48}) guides.push_back(Counter(square, chain, 7, guides).profile());
    for (int i = 3; i < argc; i++) {
        double begin = omp_get_wtime();
        int chain = std::atoi(argv[i]);
        Count e = Counter(square, chain, width, width > 0 ? guides : none).count();
        std::printf("side %d chain %d e(Q[C]) >= %a * 2^%d logarithm %.6f seconds %.0f\n", square.side, chain, e.mantissa, e.exponent,
                    logarithm(e), omp_get_wtime() - begin);
        std::fflush(stdout);
    }
}
