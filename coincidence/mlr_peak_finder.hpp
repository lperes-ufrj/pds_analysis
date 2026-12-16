#ifndef MLR_PEAK_FINDER_HPP
#define MLR_PEAK_FINDER_HPP

// Pulse finding by multiple linear regression (MLR), after
// W. Schmailzl et al., "SiPM Signal Processing via Multiple Linear Regression",
// arXiv:2304.12441.  No ROOT dependency.  The Python reference is
// pds/mlr_peak_finder.py; both follow the same steps.
//
// Model (paper eqs. 2.6-2.9):
//
//     f(n) = x0 + sum_j x_j * p[n - v_j + s],   0 <= n - v_j + s < K
//
//     y[n]  baseline-subtracted waveform, adc[n] - b (ADC), n = 0 .. I-1, I = 1024 ticks of 16 ns
//     b     noise median of the waveform (ADC), as in the legacy finder
//     p[k]  pulse template, max|p| = 1 (dimensionless), K samples (~1030 ticks for PD-VD)
//     s     template peak index, argmax_k |p[k]| (ticks; 13-36 for the PD-VD channels)
//     v_j   peak tick of pulse j (ticks)
//     x_j   amplitude of pulse j, its peak height (ADC)
//     x0    offset left after baseline subtraction (ADC), ~0
//
// For fixed v the amplitudes solve min ||A x - y||^2 through the normal
// equations A^T A x = A^T y (paper eq. 3.1), with A = [1, p shifted to each v_j].
// Peak detection (z-score, paper ref. [15]) on y then on the residual
// r = y - A x, a pulse filter on x_j, and a position optimiser (paper eq. 2.10)
// alternate as in paper Fig. 4.  See pds/mlr_peak_finder.py for the full
// description and the deviations from the paper.

#include <string>
#include <vector>

namespace mlr {

struct Config {
    int lag = 50;                    // z-score moving window (ticks)
    double z_threshold = 5.0;        // detection threshold, in noise RMS units
    double influence = 0.0;          // weight of flagged samples in the window, 0..1
    bool adaptive_std = false;       // moving std (floored at the noise RMS) instead of the noise RMS
    double pulse_filter_adc = 50.0;  // drop pulses with x_j below max(this, ...
    double pulse_filter_sigma = 5.0; // ... this * noise RMS)  (ADC)
    int opt_left = 30;               // optimiser window before the pulse peak (ticks)
    int opt_right = 10;              // optimiser window after the pulse peak (ticks)
    int max_shift = 6;               // largest optimiser shift (ticks)
    int n_restarts = 3;              // detection passes: y, then residuals
    int n_inner = 3;                 // least-squares / filter / optimiser loops per pass
    int min_separation = 8;          // pulses closer than this are merged (ticks)
    bool paper_optimizer = false;    // true: eq. 2.10 as published; false: move only pulse j
};

class PulseTemplate {
public:
    PulseTemplate() = default;
    // Normalises to max|p| = 1; throws on an empty, non-finite or zero shape.
    explicit PulseTemplate(std::vector<double> shape);
    // One value per line; '#' starts a comment (format of make_mlr_templates.py).
    static PulseTemplate load(const std::string &path);

    const std::vector<double> &shape() const { return shape_; }
    int peak() const { return peak_; }
    int size() const { return static_cast<int>(shape_.size()); }
    bool empty() const { return shape_.empty(); }

private:
    std::vector<double> shape_;
    int peak_ = 0;
};

struct Fit {
    std::vector<int> positions;      // v_j (ticks), ascending
    std::vector<double> amplitudes;  // x_j (ADC)
    double offset = 0.0;             // x0 (ADC)
    std::vector<double> model;       // y_hat (ADC)
    int restarts_used = 0;
};

// Positive z-score peaks: one tick (the maximum) per run of samples with
// u[i] - mean(window) > z_threshold * scale, scale = sigma or, with
// adaptive_std, max(std(window), sigma).  The window starts filled with the
// median of the first `lag` samples.
std::vector<int> zscorePeaks(
    const std::vector<double> &u,
    int lag,
    double z_threshold,
    double influence,
    double sigma,
    bool adaptive_std
);

// Least-squares amplitudes for fixed positions.  Returns x0 in `offset`,
// x_j in `amplitudes` and y_hat in `model`; positions are copied.
Fit solveAmplitudes(
    const std::vector<double> &y,
    const PulseTemplate &pulse,
    const std::vector<int> &positions
);

// Full algorithm on a baseline-subtracted waveform y (ADC) with noise RMS sigma (ADC).
Fit fitWaveform(
    const std::vector<double> &y,
    const PulseTemplate &pulse,
    double sigma,
    const Config &config
);

}  // namespace mlr

#endif
