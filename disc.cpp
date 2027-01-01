#include <immintrin.h>
#include <omp.h>
#include <sys/mman.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <unordered_map>
#include <vector>

using std::vector;
using Heights = std::array<uint8_t, 12>;

struct Point {
    int x;
    int y;
};

bool precedes(const Point& p, const Point& q) {
    return p.x < q.x && p.y <= q.y;
}

void round_down() {
    _MM_SET_ROUNDING_MODE(_MM_ROUND_DOWN);
    _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
    _MM_SET_DENORMALS_ZERO_MODE(_MM_DENORMALS_ZERO_ON);
}

struct Disc {
    int points = 0;
    int lines = 0;
    vector<int> length;
    vector<vector<vector<int>>> required;

    explicit Disc(int limit) {
        int reach = 1;
        while ((reach + 2) * (reach + 2) + 1 <= limit) reach += 2;
        vector<vector<Point>> line;
        for (int b = -reach; b <= reach; b += 2) {
            vector<Point> row;
            for (int a = -reach; a <= reach; a += 2)
                if (a * a + b * b <= limit) row.push_back({2 * a - b, a + 2 * b});
            points += row.size();
            length.push_back(row.size());
            line.push_back(row);
        }
        lines = line.size();
        required.assign(lines, vector<vector<int>>(lines));
        for (int i = 0; i < lines; i++)
            for (int j = 0; j < lines; j++) {
                required[i][j].assign(length[j] + 1, 0);
                for (int r = 1; r <= length[j]; r++)
                    for (const Point& p : line[i])
                        if (precedes(p, line[j][r - 1])) required[i][j][r]++;
            }
    }

    void ideals(int begin, int end, int j, Heights& heights, vector<Heights>& found) const {
        if (j == end) {
            found.push_back(heights);
            return;
        }
        int lowest = 0;
        for (int i = begin; i < j; i++) lowest = std::max(lowest, required[j][i][heights[i - begin]]);
        for (int h = lowest; h <= length[j]; h++) {
            for (int i = begin; i < j; i++)
                if (required[i][j][h] > heights[i - begin]) return;
            heights[j - begin] = h;
            ideals(begin, end, j + 1, heights, found);
        }
    }
};

struct Ring {
    size_t size;
    size_t bytes;
    float* data;

    explicit Ring(size_t floats) {
        size_t page = 1 << 21;
        bytes = (floats * 4 + page - 1) / page * page;
        size = bytes / 4;
        int file = memfd_create("ring", 0);
        if (file < 0 || ftruncate(file, bytes) != 0) std::exit(1);
        char* base = (char*)mmap(nullptr, 2 * bytes, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
        if (base == MAP_FAILED) std::exit(1);
        for (int copy = 0; copy < 2; copy++) {
            void* place = mmap(base + copy * bytes, bytes, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_FIXED, file, 0);
            if (place == MAP_FAILED) std::exit(1);
        }
        close(file);
        madvise(base, 2 * bytes, MADV_HUGEPAGE);
        data = (float*)base;
    }

    ~Ring() {
        munmap(data, 2 * bytes);
    }
};

struct Run {
    int to;
    int from;
    int length;
};

void append(vector<Run>& runs, int to, int from) {
    if (!runs.empty()) {
        Run& last = runs.back();
        if (last.to + last.length == to && last.from + last.length == from) {
            last.length++;
            return;
        }
    }
    runs.push_back({to, from, 1});
}

void add(float* to, const float* from, int count) {
    for (int i = 0; i < count; i++) to[i] += from[i];
}

uint64_t key(const Heights& heights) {
    uint64_t packed = 0;
    for (int h : heights) packed = packed * 32 + h;
    return packed;
}

int sum(const Heights& heights) {
    int total = 0;
    for (int h : heights) total += h;
    return total;
}

struct Count {
    double mantissa;
    int exponent;
};

struct Counter {
    const Disc& disc;
    int half;
    int right_points = 0;
    int classes = 0;
    vector<Heights> left;
    vector<int> left_sum;
    vector<int> left_class;
    vector<vector<Heights>> right;
    vector<vector<vector<int>>> fitting;
    vector<vector<int>> left_parent;
    vector<vector<int>> left_change;
    vector<vector<vector<Run>>> right_runs;
    vector<vector<vector<Run>>> change_runs;
    std::unordered_map<uint64_t, int> left_index;
    vector<std::unordered_map<uint64_t, int>> right_index;

    explicit Counter(const Disc& d) : disc(d), half(d.lines / 2) {
        list_halves();
        index_right();
        link_right();
        link_left();
    }

    void list_halves() {
        Heights heights{};
        disc.ideals(0, half, 0, heights, left);
        std::map<vector<int>, int> known;
        vector<vector<int>> ranges;
        for (size_t a = 0; a < left.size(); a++) {
            left_index[key(left[a])] = a;
            left_sum.push_back(sum(left[a]));
            vector<int> range(2 * half);
            for (int j = 0; j < half; j++) {
                int low = 0;
                int high = disc.length[half + j];
                for (int i = 0; i < half; i++) {
                    low = std::max(low, disc.required[half + j][i][left[a][i]]);
                    while (disc.required[i][half + j][high] > left[a][i]) high--;
                }
                range[j] = low;
                range[half + j] = high;
            }
            auto entry = known.emplace(range, ranges.size());
            if (entry.second) ranges.push_back(range);
            left_class.push_back(entry.first->second);
        }
        classes = ranges.size();

        vector<Heights> all;
        disc.ideals(half, disc.lines, half, heights, all);
        for (int j = half; j < disc.lines; j++) right_points += disc.length[j];
        right.resize(right_points + 1);
        for (const Heights& b : all) right[sum(b)].push_back(b);
        fitting.assign(classes, vector<vector<int>>(right_points + 1));
#pragma omp parallel for schedule(dynamic, 1)
        for (int c = 0; c < classes; c++)
            for (int s = 0; s <= right_points; s++)
                for (size_t b = 0; b < right[s].size(); b++) {
                    bool fits = true;
                    for (int j = 0; j < half; j++)
                        if (right[s][b][j] < ranges[c][j] || right[s][b][j] > ranges[c][half + j]) fits = false;
                    if (fits) fitting[c][s].push_back(b);
                }
    }

    void index_right() {
        right_index.resize(right_points + 1);
#pragma omp parallel for schedule(dynamic, 1)
        for (int s = 0; s <= right_points; s++)
            for (size_t b = 0; b < right[s].size(); b++) right_index[s][key(right[s][b])] = b;
    }

    void link_right() {
        vector<vector<vector<int>>> lower(right_points + 1, vector<vector<int>>(half));
#pragma omp parallel for schedule(dynamic, 1)
        for (int s = 1; s <= right_points; s++)
            for (int i = 0; i < half; i++) {
                lower[s][i].assign(right[s].size(), -1);
                for (size_t b = 0; b < right[s].size(); b++) {
                    Heights heights = right[s][b];
                    if (heights[i] == 0) continue;
                    heights[i]--;
                    auto entry = right_index[s - 1].find(key(heights));
                    if (entry != right_index[s - 1].end()) lower[s][i][b] = entry->second;
                }
            }
        right_runs.assign(classes, vector<vector<Run>>(right_points + 1));
#pragma omp parallel for schedule(dynamic, 1)
        for (int c = 0; c < classes; c++)
            for (int s = 1; s <= right_points; s++) {
                vector<int> position(right[s - 1].size(), -1);
                for (size_t t = 0; t < fitting[c][s - 1].size(); t++) position[fitting[c][s - 1][t]] = t;
                for (int i = 0; i < half; i++)
                    for (size_t t = 0; t < fitting[c][s].size(); t++) {
                        int b = lower[s][i][fitting[c][s][t]];
                        if (b >= 0 && position[b] >= 0) append(right_runs[c][s], t, position[b]);
                    }
            }
    }

    void link_left() {
        left_parent.assign(half, vector<int>(left.size(), -1));
        left_change.assign(half, vector<int>(left.size(), -1));
        std::map<std::array<int, 2>, int> known;
        vector<std::array<int, 2>> changes;
        for (size_t a = 0; a < left.size(); a++)
            for (int i = 0; i < half; i++) {
                if (left[a][i] == 0) continue;
                Heights heights = left[a];
                heights[i]--;
                auto parent = left_index.find(key(heights));
                if (parent == left_index.end()) continue;
                left_parent[i][a] = parent->second;
                std::array<int, 2> change = {left_class[a], left_class[parent->second]};
                if (change[0] == change[1]) continue;
                auto entry = known.emplace(change, changes.size());
                if (entry.second) changes.push_back(change);
                left_change[i][a] = entry.first->second;
            }
        change_runs.assign(changes.size(), vector<vector<Run>>(right_points + 1));
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t v = 0; v < changes.size(); v++)
            for (int s = 0; s <= right_points; s++) {
                const vector<int>& to = fitting[changes[v][0]][s];
                const vector<int>& from = fitting[changes[v][1]][s];
                size_t j = 0;
                for (size_t t = 0; t < to.size(); t++) {
                    while (j < from.size() && from[j] < to[t]) j++;
                    if (j < from.size() && from[j] == to[t]) append(change_runs[v][s], t, j);
                }
            }
    }

    vector<size_t> offsets(int level) const {
        vector<size_t> offset(left.size() + 1, 0);
        for (size_t a = 0; a < left.size(); a++) {
            int s = level - left_sum[a];
            size_t length = s >= 0 && s <= right_points ? fitting[left_class[a]][s].size() : 0;
            offset[a + 1] = offset[a] + length;
        }
        return offset;
    }

    void fill_row(size_t a, int level, float* row, size_t length, const float* old, const vector<size_t>& old_offset) const {
        int s = level - left_sum[a];
        std::fill(row, row + length, 0.0f);
        for (int i = 0; i < half; i++) {
            int parent = left_parent[i][a];
            if (parent < 0) continue;
            const float* source = old + old_offset[parent];
            int change = left_change[i][a];
            if (change < 0) {
                add(row, source, length);
                continue;
            }
            for (const Run& run : change_runs[change][s]) add(row + run.to, source + run.from, run.length);
        }
        if (s == 0) return;
        const float* source = old + old_offset[a];
        for (const Run& run : right_runs[left_class[a]][s]) add(row + run.to, source + run.from, run.length);
    }

    Count count() const {
        const size_t block = 2048;
        size_t rows = left.size();
        size_t blocks = (rows + block - 1) / block;
        int middle = disc.points / 2;

        size_t room = 1024;
        vector<size_t> offset = offsets(0);
        for (int level = 1; level <= middle; level++) {
            vector<size_t> old_offset = offset;
            offset = offsets(level);
            for (size_t k = 0; k < blocks; k++) {
                size_t end = std::min(rows, (k + 1) * block);
                room = std::max(room, old_offset[end] + offset[rows] - offset[k * block]);
            }
        }

        Ring ring(room + 1024);
        size_t start = 0;
        int exponent = 0;
        float largest = 1;
        offset = offsets(0);
        ring.data[0] = 1;
        for (int level = 1; level <= middle; level++) {
            vector<size_t> old_offset = offset;
            offset = offsets(level);
            const float* old = ring.data + start;
            float* now = ring.data + start + ring.size - offset[rows];
            float factor = 1;
            int size = std::ilogb(largest);
            if (size > 104) {
                factor = std::ldexp(1.0f, 84 - size);
                exponent += size - 84;
            }
            int32_t largest_bits = 0;
#pragma omp parallel reduction(max : largest_bits)
            {
                round_down();
                for (size_t k = blocks; k-- > 0;) {
                    size_t end = std::min(rows, (k + 1) * block);
#pragma omp for schedule(dynamic, 32)
                    for (size_t a = k * block; a < end; a++) {
                        size_t length = offset[a + 1] - offset[a];
                        if (length == 0) continue;
                        float* row = now + offset[a];
                        fill_row(a, level, row, length, old, old_offset);
                        if (factor != 1)
                            for (size_t i = 0; i < length; i++) row[i] *= factor;
                        const int32_t* bits = (const int32_t*)row;
                        int32_t here = 0;
                        for (size_t i = 0; i < length; i++) here = std::max(here, bits[i]);
                        largest_bits = std::max(largest_bits, here);
                    }
                }
            }
            largest = *(const float*)&largest_bits;
            start = (start + ring.size - offset[rows]) % ring.size;
        }
        return {join(ring.data + start, offset, middle), 2 * exponent};
    }

    double join(const float* value, const vector<size_t>& offset, int middle) const {
        vector<int> left_image(left.size());
        for (size_t a = 0; a < left.size(); a++) {
            Heights image{};
            for (int i = 0; i < half; i++) image[half - 1 - i] = disc.length[i] - left[a][i];
            left_image[a] = right_index[sum(image)].at(key(image));
        }
        vector<vector<int>> right_image(right_points + 1);
        for (int s = 0; s <= right_points; s++)
            for (const Heights& b : right[s]) {
                Heights image{};
                for (int i = 0; i < half; i++) image[half - 1 - i] = disc.length[half + i] - b[i];
                right_image[s].push_back(left_index.at(key(image)));
            }

        vector<double> part(left.size(), 0);
#pragma omp parallel
        {
            round_down();
            vector<int> column(classes);
#pragma omp for schedule(dynamic, 64)
            for (size_t a = 0; a < left.size(); a++) {
                size_t length = offset[a + 1] - offset[a];
                if (length == 0) continue;
                int s = middle - left_sum[a];
                const vector<int>& mine = fitting[left_class[a]][s];
                std::fill(column.begin(), column.end(), -1);
                double total = 0;
                for (size_t i = 0; i < length; i++) {
                    int other = right_image[s][mine[i]];
                    int c = left_class[other];
                    if (column[c] < 0) {
                        const vector<int>& theirs = fitting[c][s];
                        column[c] = std::lower_bound(theirs.begin(), theirs.end(), left_image[a]) - theirs.begin();
                    }
                    if (i + 16 < length) {
                        int later = right_image[s][mine[i + 16]];
                        _mm_prefetch((const char*)(value + offset[later] + std::max(0, column[left_class[later]])), _MM_HINT_T0);
                    }
                    total += (double)value[offset[a] + i] * (double)value[offset[other] + column[c]];
                }
                part[a] = total;
            }
        }
        unsigned mode = _mm_getcsr();
        round_down();
        double total = 0;
        for (double v : part) total += v;
        _mm_setcsr(mode);
        return total;
    }
};

int main(int argc, char** argv) {
    for (int i = 1; i < argc; i++) {
        double begin = omp_get_wtime();
        Disc disc(std::atoi(argv[i]));
        Counter counter(disc);
        Count e = counter.count();
        double logarithm = std::log(e.mantissa) + e.exponent * std::log(2.0);
        double psi = std::exp((2 * logarithm - std::lgamma(disc.points + 1.0)) / disc.points);
        std::printf("R %s points %d e(P) >= %a * 2^%d psi %.7f seconds %.0f\n", argv[i], disc.points, e.mantissa, e.exponent, psi,
                    omp_get_wtime() - begin);
        std::fflush(stdout);
    }
}
