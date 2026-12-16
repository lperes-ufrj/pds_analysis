#include "mlr_peak_finder.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace mlr {

namespace {

// Rows [first, last) of the column of a pulse with peak at v, and the template
// index of row `first`: A[n][j] = p[n - v + s] for first <= n < last.
struct Column {
    int first = 0;
    int last = 0;
    int offset = 0;  // template index at row `first`
};

Column column(int n_samples, const PulseTemplate &pulse, int v)
{
    Column c;
    c.first = std::max(0, v - pulse.peak());
    c.last = std::min(n_samples, v - pulse.peak() + pulse.size());
    if (c.last < c.first) c.last = c.first;
    c.offset = c.first - v + pulse.peak();
    return c;
}

// In-place Cholesky solve of the symmetric positive definite system B x = c
// (n x n, row-major).  Returns false if B is not positive definite.
bool choleskySolve(std::vector<double> &b, std::vector<double> &c, std::size_t n)
{
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            double sum = b[i * n + j];
            for (std::size_t k = 0; k < j; ++k) sum -= b[i * n + k] * b[j * n + k];
            if (i == j) {
                if (!(sum > 0.0)) return false;
                b[i * n + i] = std::sqrt(sum);
            } else {
                b[i * n + j] = sum / b[j * n + j];
            }
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        double sum = c[i];
        for (std::size_t k = 0; k < i; ++k) sum -= b[i * n + k] * c[k];
        c[i] = sum / b[i * n + i];
    }
    for (std::size_t ii = n; ii-- > 0;) {
        double sum = c[ii];
        for (std::size_t k = ii + 1; k < n; ++k) sum -= b[k * n + ii] * c[k];
        c[ii] = sum / b[ii * n + ii];
    }
    return true;
}

double pulseValue(const PulseTemplate &pulse, int tick, int v)
{
    const int q = tick - v + pulse.peak();
    if (q < 0 || q >= pulse.size()) return 0.0;
    return pulse.shape()[static_cast<std::size_t>(q)];
}

// 0, -1, +1, -2, +2, ...: ties keep the smallest shift.
std::vector<int> shiftOrder(int max_shift)
{
    std::vector<int> order{0};
    for (int k = 1; k <= max_shift; ++k) {
        order.push_back(-k);
        order.push_back(k);
    }
    return order;
}

std::vector<int> optimizePositions(
    const std::vector<double> &y,
    const std::vector<double> &y_hat,
    const PulseTemplate &pulse,
    const std::vector<int> &positions,
    const std::vector<double> &amplitudes,
    const Config &config
)
{
    const int n = static_cast<int>(y.size());
    const std::vector<int> shifts = shiftOrder(config.max_shift);
    std::vector<int> moved;
    moved.reserve(positions.size());
    for (std::size_t j = 0; j < positions.size(); ++j) {
        const int v = positions[j];
        const double x = amplitudes[j];
        int best_shift = 0;
        double best_loss = std::numeric_limits<double>::infinity();
        if (config.paper_optimizer) {
            // L(ns) = sum_{i=v-a}^{v+b} (y[i + ns] - y_hat[i])^2   (paper eq. 2.10)
            const int lo = std::max(0, v - config.opt_left);
            const int hi = std::min(n - 1, v + config.opt_right);
            for (const int ns : shifts) {
                if (lo + ns < 0 || hi + ns > n - 1) continue;
                double loss = 0.0;
                for (int i = lo; i <= hi; ++i) {
                    const double d = y[static_cast<std::size_t>(i + ns)] - y_hat[static_cast<std::size_t>(i)];
                    loss += d * d;
                }
                if (loss < best_loss) {
                    best_loss = loss;
                    best_shift = ns;
                }
            }
        } else {
            // Only pulse j moves: L(ns) = sum_W (y - y_hat + x p(v) - x p(v + ns))^2
            const int lo = std::max(0, v - config.opt_left - config.max_shift);
            const int hi = std::min(n - 1, v + config.opt_right + config.max_shift);
            for (const int ns : shifts) {
                if (v + ns < 0 || v + ns >= n) continue;
                double loss = 0.0;
                for (int i = lo; i <= hi; ++i) {
                    const auto ui = static_cast<std::size_t>(i);
                    const double d = y[ui] - y_hat[ui] + x * pulseValue(pulse, i, v)
                        - x * pulseValue(pulse, i, v + ns);
                    loss += d * d;
                }
                if (loss < best_loss) {
                    best_loss = loss;
                    best_shift = ns;
                }
            }
        }
        moved.push_back(v + best_shift);
    }
    return moved;
}

// One pulse per cluster closer than min_separation; the largest amplitude survives.
std::vector<int> mergeClose(
    const std::vector<int> &positions,
    const std::vector<double> &amplitudes,
    int min_separation
)
{
    std::vector<std::size_t> order(positions.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return positions[a] < positions[b];
    });
    std::vector<int> kept;
    std::vector<double> kept_amplitude;
    for (const std::size_t i : order) {
        if (!kept.empty() && positions[i] - kept.back() < min_separation) {
            if (amplitudes[i] > kept_amplitude.back()) {
                kept.back() = positions[i];
                kept_amplitude.back() = amplitudes[i];
            }
            continue;
        }
        kept.push_back(positions[i]);
        kept_amplitude.push_back(amplitudes[i]);
    }
    return kept;
}

}  // namespace

PulseTemplate::PulseTemplate(std::vector<double> shape) : shape_(std::move(shape))
{
    if (shape_.size() < 2) throw std::runtime_error("MLR template needs at least 2 samples");
    double maximum = 0.0;
    for (std::size_t k = 0; k < shape_.size(); ++k) {
        if (!std::isfinite(shape_[k])) throw std::runtime_error("MLR template has a non-finite sample");
        if (std::abs(shape_[k]) > maximum) {
            maximum = std::abs(shape_[k]);
            peak_ = static_cast<int>(k);
        }
    }
    if (maximum <= 0.0) throw std::runtime_error("MLR template is identically zero");
    for (double &value : shape_) value /= maximum;
}

PulseTemplate PulseTemplate::load(const std::string &path)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Could not open MLR template: " + path);
    std::vector<double> values;
    std::string line;
    while (std::getline(input, line)) {
        const auto hash = line.find('#');
        if (hash != std::string::npos) line.erase(hash);
        std::istringstream fields(line);
        double value = 0.0;
        while (fields >> value) values.push_back(value);
        if (!fields.eof()) throw std::runtime_error("Bad number in MLR template " + path + ": " + line);
    }
    try {
        return PulseTemplate(std::move(values));
    } catch (const std::exception &error) {
        throw std::runtime_error(std::string(error.what()) + " (" + path + ")");
    }
}

std::vector<int> zscorePeaks(
    const std::vector<double> &u,
    int lag,
    double z_threshold,
    double influence,
    double sigma,
    bool adaptive_std
)
{
    const std::size_t n = u.size();
    std::vector<int> peaks;
    if (n == 0) return peaks;
    const std::size_t window_size = static_cast<std::size_t>(
        std::max(1, std::min(lag, static_cast<int>(n)))
    );
    std::vector<double> head(u.begin(), u.begin() + static_cast<std::ptrdiff_t>(window_size));
    // median as numpy: mean of the two middle values for an even count
    std::sort(head.begin(), head.end());
    const double median = window_size % 2
        ? head[window_size / 2]
        : 0.5 * (head[window_size / 2 - 1] + head[window_size / 2]);

    std::vector<double> window(window_size, median);
    double total = median * static_cast<double>(window_size);
    double total2 = median * median * static_cast<double>(window_size);
    std::size_t next = 0;
    double previous = median;
    std::vector<char> flagged(n, 0);
    const double count = static_cast<double>(window_size);
    for (std::size_t i = 0; i < n; ++i) {
        const double mean = total / count;
        double scale = sigma;
        if (adaptive_std) {
            scale = std::max(std::sqrt(std::max(total2 / count - mean * mean, 0.0)), sigma);
        }
        double value = u[i];
        if (u[i] - mean > z_threshold * scale) {
            flagged[i] = 1;
            value = influence * u[i] + (1.0 - influence) * previous;
        }
        const double old = window[next];
        window[next] = value;
        next = (next + 1) % window_size;
        total += value - old;
        total2 += value * value - old * old;
        previous = value;
    }
    for (std::size_t i = 0; i < n;) {
        if (!flagged[i]) {
            ++i;
            continue;
        }
        std::size_t j = i;
        while (j + 1 < n && flagged[j + 1]) ++j;
        std::size_t best = i;
        for (std::size_t k = i + 1; k <= j; ++k) {
            if (u[k] > u[best]) best = k;
        }
        peaks.push_back(static_cast<int>(best));
        i = j + 1;
    }
    return peaks;
}

Fit solveAmplitudes(
    const std::vector<double> &y,
    const PulseTemplate &pulse,
    const std::vector<int> &positions
)
{
    const int n_samples = static_cast<int>(y.size());
    const std::size_t m = positions.size() + 1;
    const std::vector<double> &p = pulse.shape();

    std::vector<Column> columns(m);
    columns[0] = {0, n_samples, 0};
    for (std::size_t j = 1; j < m; ++j) columns[j] = column(n_samples, pulse, positions[j - 1]);
    const auto entry = [&](std::size_t j, int row) {
        if (j == 0) return 1.0;
        const Column &c = columns[j];
        return p[static_cast<std::size_t>(c.offset + row - c.first)];
    };

    // B = A^T A (paper eqs. 3.2-3.4, computed over the overlap of the two columns),
    // c = A^T y
    std::vector<double> b(m * m, 0.0);
    std::vector<double> c(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            const int first = std::max(columns[i].first, columns[j].first);
            const int last = std::min(columns[i].last, columns[j].last);
            double sum = 0.0;
            for (int row = first; row < last; ++row) sum += entry(i, row) * entry(j, row);
            b[i * m + j] = sum;
            b[j * m + i] = sum;
        }
        double sum = 0.0;
        for (int row = columns[i].first; row < columns[i].last; ++row) {
            sum += entry(i, row) * y[static_cast<std::size_t>(row)];
        }
        c[i] = sum;
    }
    double trace = 0.0;
    for (std::size_t i = 0; i < m; ++i) trace += b[i * m + i];
    for (std::size_t i = 0; i < m; ++i) b[i * m + i] += 1e-12 * trace / static_cast<double>(m);
    if (!choleskySolve(b, c, m)) {
        throw std::runtime_error("MLR normal matrix is not positive definite");
    }

    Fit fit;
    fit.positions = positions;
    fit.offset = c[0];
    fit.amplitudes.assign(c.begin() + 1, c.end());
    fit.model.assign(y.size(), c[0]);
    for (std::size_t j = 1; j < m; ++j) {
        for (int row = columns[j].first; row < columns[j].last; ++row) {
            fit.model[static_cast<std::size_t>(row)] += c[j] * entry(j, row);
        }
    }
    return fit;
}

Fit fitWaveform(
    const std::vector<double> &y,
    const PulseTemplate &pulse,
    double sigma,
    const Config &config
)
{
    if (pulse.empty()) throw std::runtime_error("MLR peak finder called without a template");
    const double keep_threshold = std::max(config.pulse_filter_adc, config.pulse_filter_sigma * sigma);

    const auto solve_and_filter = [&](std::vector<int> positions) {
        Fit fit = solveAmplitudes(y, pulse, positions);
        while (!fit.positions.empty()
               && std::any_of(fit.amplitudes.begin(), fit.amplitudes.end(),
                              [&](double x) { return x < keep_threshold; })) {
            std::vector<int> kept;
            for (std::size_t j = 0; j < fit.positions.size(); ++j) {
                if (fit.amplitudes[j] >= keep_threshold) kept.push_back(fit.positions[j]);
            }
            fit = solveAmplitudes(y, pulse, kept);
        }
        return fit;
    };

    Fit fit = solveAmplitudes(y, pulse, {});
    std::vector<double> residual(y.size());
    for (std::size_t i = 0; i < y.size(); ++i) residual[i] = y[i] - fit.model[i];
    std::vector<int> positions;
    int used = 0;

    for (int restart = 0; restart < config.n_restarts; ++restart) {
        const std::vector<int> candidates = zscorePeaks(
            restart == 0 ? y : residual, config.lag, config.z_threshold,
            config.influence, sigma, config.adaptive_std
        );
        std::vector<int> fresh;
        for (const int candidate : candidates) {
            const bool far = std::all_of(positions.begin(), positions.end(), [&](int v) {
                return std::abs(candidate - v) >= config.min_separation;
            });
            if (far) fresh.push_back(candidate);
        }
        if (fresh.empty()) break;
        used = restart + 1;
        positions.insert(positions.end(), fresh.begin(), fresh.end());
        std::sort(positions.begin(), positions.end());

        for (int inner = 0; inner < config.n_inner; ++inner) {
            fit = solve_and_filter(positions);
            positions = fit.positions;
            if (positions.empty()) break;
            std::vector<int> moved = optimizePositions(
                y, fit.model, pulse, positions, fit.amplitudes, config
            );
            moved = mergeClose(moved, fit.amplitudes, config.min_separation);
            if (moved == positions) break;
            positions = moved;
            std::sort(positions.begin(), positions.end());
        }
        fit = solve_and_filter(positions);
        positions = fit.positions;
        for (std::size_t i = 0; i < y.size(); ++i) residual[i] = y[i] - fit.model[i];
    }
    fit.restarts_used = used;
    return fit;
}

}  // namespace mlr
