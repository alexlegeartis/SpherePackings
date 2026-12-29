// Integral enumeration of a reduced positive definite form. The Python
// driver proves the coefficient bounds and the downward LDL estimates.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using I = std::int64_t;
constexpr int n = 40, split = 32;
constexpr I scale = 16384;
using Row = std::array<int, n>;
using Point = std::array<std::int8_t, n>;
using Shell = std::vector<Point>;
Row form[n], lower[n], weight, error, bound, residue;
int step;
I cap;
struct Job {
    Row offset;
    Point v;
    I left;
    bool started;
};
std::vector<Job> jobs;

void scan(int i, I left, const Row &s, Point &v, bool started, Shell &found) {
    // All candidate integers on either side of -s[i]/scale, nearest first.
    I z = s[i] + scale * residue[i], m = scale * step;
    int first = residue[i] - step * int(z >= 0 ? z / m : -((-z + m - 1) / m));
    for (int dir : {1, -1}) {
        int y = first - (dir < 0 ? step : 0);
        if (!started && dir < 0)
            break;
        if (dir * y < -bound[i])
            y += dir * step * ((-bound[i] - dir * y + step - 1) / step);
        for (; std::abs(y) <= bound[i]; y += dir * step) {
            I r = std::max<I>(0, std::abs(scale * y + s[i]) - error[i]);
            I rest = left - weight[i] * r * r;
            if (rest < 0)
                break;
            v[i] = static_cast<std::int8_t>(y);
            if (i == 0) {
                if (!started && !y)
                    continue;
                I q = 0;
                for (int a = 0; a < n; ++a)
                    if (v[a])
                        for (int b = 0; b < n; ++b)
                            q += I(v[a]) * v[b] * form[a][b];
                if (q <= cap)
                    found.push_back(v);
            } else {
                Row t;
                for (int j = 0; j < i; ++j)
                    t[j] = s[j] + y * lower[i][j];
                if (i == split) {
                    std::fill(t.begin() + i, t.end(), 0);
                    jobs.push_back({t, v, rest, started || y});
                } else
                    scan(i - 1, rest, t, v, started || y, found);
            }
        }
    }
}

int main() {
    std::cin >> cap >> step;
    for (auto *m : {form, lower})
        for (int i = 0; i < n; ++i)
            for (auto &z : m[i])
                std::cin >> z;
    for (auto *m : {&weight, &error, &bound, &residue})
        for (auto &z : *m)
            std::cin >> z;
    if (!std::cin || cap < 1 || cap > 48 || (step != 1 && step != 3))
        return 1;
    Shell result;
    Point v{};
    scan(n - 1, cap * scale * scale * scale, Row{}, v, step == 3, result);
#pragma omp parallel
    {
        Shell local;
#pragma omp for schedule(dynamic, 8)
        for (int k = 0; k < int(jobs.size()); ++k) {
            auto job = jobs[k];
            scan(split - 1, job.left, job.offset, job.v, job.started, local);
        }
#pragma omp critical
        result.insert(result.end(), local.begin(), local.end());
    }
    static_assert(sizeof(Point) == n);
    std::cout.write(reinterpret_cast<const char *>(result.data()), n * result.size());
    return !std::cout;
}
