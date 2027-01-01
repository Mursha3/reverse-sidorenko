#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

using std::vector;

struct Point {
    int x;
    int y;
};

bool precedes(const Point& p, const Point& q) {
    return p.x < q.x && p.y <= q.y;
}

vector<Point> points(int reach, int limit) {
    vector<Point> out;
    for (int a = -reach; a <= reach; a += 2)
        for (int b = -reach; b <= reach; b += 2)
            if (a * a + b * b <= limit) out.push_back({2 * a - b, a + 2 * b});
    return out;
}

struct Order {
    int size;
    vector<vector<int>> covers;
    vector<int> below;
    vector<double> above;

    Order(const vector<Point>& point, int chain) {
        int count = point.size();
        size = count * chain;
        covers.resize(size);
        below.assign(size, 0);
        above.assign(size, 0);
        for (int i = 0; i < count; i++) {
            int higher = 0;
            for (int j = 0; j < count; j++) higher += precedes(point[i], point[j]);
            for (int k = 0; k < chain; k++) above[i * chain + k] = higher * chain + chain - k;
            for (int k = 0; k + 1 < chain; k++) link(i * chain + k, i * chain + k + 1);
            for (int j = 0; j < count; j++) {
                if (!precedes(point[i], point[j])) continue;
                bool direct = true;
                for (int k = 0; k < count; k++)
                    if (precedes(point[i], point[k]) && precedes(point[k], point[j])) direct = false;
                if (direct) link(i * chain + chain - 1, j * chain);
            }
        }
    }

    void link(int lower, int upper) {
        covers[lower].push_back(upper);
        below[upper]++;
    }
};

struct Particle {
    vector<uint8_t> missing;
    vector<int> open;
    double weight;
};

double estimate(const Order& order, int count, uint64_t seed) {
    std::mt19937_64 generator(seed);
    std::uniform_real_distribution<double> uniform(0, 1);
    Particle start;
    start.weight = 0;
    for (int i = 0; i < order.size; i++) {
        start.missing.push_back(order.below[i]);
        if (order.below[i] == 0) start.open.push_back(i);
    }
    vector<Particle> particles(count, start);
    vector<Particle> chosen(count, start);
    vector<double> scaled(count);
    double answer = 0;
    for (int step = 1; step <= order.size; step++) {
        double highest = -1e300;
        for (Particle& p : particles) {
            double total = 0;
            for (int i : p.open) total += order.above[i];
            double place = uniform(generator) * total;
            size_t pick = 0;
            while (pick + 1 < p.open.size() && place >= order.above[p.open[pick]]) {
                place -= order.above[p.open[pick]];
                pick++;
            }
            int element = p.open[pick];
            p.weight += std::log(total / order.above[element]);
            highest = std::max(highest, p.weight);
            p.open[pick] = p.open.back();
            p.open.pop_back();
            for (int upper : order.covers[element]) {
                p.missing[upper]--;
                if (p.missing[upper] == 0) p.open.push_back(upper);
            }
        }
        double sum = 0;
        double squares = 0;
        for (int p = 0; p < count; p++) {
            scaled[p] = std::exp(particles[p].weight - highest);
            sum += scaled[p];
            squares += scaled[p] * scaled[p];
        }
        if (step < order.size && sum * sum / squares > 0.6 * count) continue;
        answer += highest + std::log(sum / count);
        double shift = uniform(generator);
        double reached = 0;
        int next = 0;
        for (int p = 0; p < count; p++) {
            reached += scaled[p] / sum * count;
            while (next < count && (shift + next < reached || p + 1 == count)) {
                chosen[next] = particles[p];
                chosen[next].weight = 0;
                next++;
            }
        }
        particles.swap(chosen);
    }
    return answer;
}

int main(int argc, char** argv) {
    bool disc = std::string(argv[1]) == "disc";
    int size = std::atoi(argv[2]);
    int chain = std::atoi(argv[3]);
    int particles = std::atoi(argv[4]);
    int batches = std::atoi(argv[5]);
    Order order(disc ? points(41, size) : points(size - 1, 2 * size * size), chain);
    vector<double> logarithm(batches);
#pragma omp parallel for schedule(dynamic, 1)
    for (int b = 0; b < batches; b++) logarithm[b] = estimate(order, particles, 1000003ull * size + 97ull * chain + b);
    double highest = *std::max_element(logarithm.begin(), logarithm.end());
    double mean = 0;
    for (double v : logarithm) mean += std::exp(v - highest) / batches;
    double spread = 0;
    for (double v : logarithm) spread += std::pow(std::exp(v - highest) - mean, 2);
    double error = std::sqrt(spread / (batches - 1) / batches) / mean;
    std::printf("%s %d chain %d elements %d logarithm %.4f error %.4f\n", argv[1], size, chain, order.size, highest + std::log(mean), error);
}
