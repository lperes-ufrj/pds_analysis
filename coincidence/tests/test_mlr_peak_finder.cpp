// Checks of the multiple-linear-regression peak finder (mlr_peak_finder.cpp)
// and of its use through WaveformAnalyzer::findPeak.
//
//   test_mlr_peak_finder INI                 synthetic-waveform checks
//   test_mlr_peak_finder INI --dump IN OUT   run both finders on the waveforms
//                                            in IN (one per line: channel then
//                                            the ADC samples) and write one
//                                            result line per waveform to OUT,
//                                            for the comparison with
//                                            pds/mlr_peak_finder.py
//
// INI is coincidence/waveform_intervals_mlr.ini.  Synthetic waveforms are
//     adc[n] = round(B + sum_j x_j p[n - v_j + s] + noise[n])
// with B = 2380 ADC (typical M8 baseline), p the channel-2080 template,
// x_j amplitudes (ADC), v_j peak ticks and Gaussian noise of RMS 9.6 ADC
// (measured M8 baseline noise, selection_cuts_*.txt).

#include "../coincidence_lib.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <unistd.h>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int failures = 0;

void check(bool condition, const std::string &message)
{
    if (!condition) {
        ++failures;
        std::cerr << "FAIL: " << message << '\n';
    } else {
        std::cout << "ok: " << message << '\n';
    }
}

struct Pulse {
    int tick;
    double amplitude;
};

std::vector<short> synthesize(
    const mlr::PulseTemplate &pulse,
    const std::vector<Pulse> &pulses,
    std::mt19937 &rng,
    double noise_rms = 9.6,
    double baseline = 2380.0,
    std::size_t n_samples = 1024
)
{
    std::normal_distribution<double> noise(0.0, noise_rms);
    std::vector<short> adc(n_samples);
    for (std::size_t n = 0; n < n_samples; ++n) {
        double value = baseline + noise(rng);
        for (const Pulse &p : pulses) {
            const int q = static_cast<int>(n) - p.tick + pulse.peak();
            if (q >= 0 && q < pulse.size()) value += p.amplitude * pulse.shape()[static_cast<std::size_t>(q)];
        }
        adc[n] = static_cast<short>(std::lround(value));
    }
    return adc;
}

std::string writeIni(const std::filesystem::path &dir, const std::string &name, const std::string &text)
{
    const auto path = dir / name;
    std::ofstream(path) << text;
    return path.string();
}

int dump(const WaveformAnalyzer &mlr_analyzer, const WaveformAnalyzer &legacy_analyzer,
         const std::string &in_path, const std::string &out_path)
{
    std::ifstream input(in_path);
    std::ofstream output(out_path);
    if (!input || !output) throw std::runtime_error("cannot open dump files");
    output.precision(10);
    std::string line;
    std::size_t count = 0;
    double seconds_mlr = 0.0;
    double seconds_legacy = 0.0;
    while (std::getline(input, line)) {
        std::istringstream fields(line);
        unsigned int channel = 0;
        fields >> channel;
        std::vector<short> adc;
        int value = 0;
        while (fields >> value) adc.push_back(static_cast<short>(value));
        auto t0 = std::chrono::steady_clock::now();
        const PeakSearchResult legacy = legacy_analyzer.findPeak(adc, channel);
        auto t1 = std::chrono::steady_clock::now();
        const mlr::Fit fit = mlr_analyzer.mlrFit(adc, channel);
        const PeakSearchResult peak = mlr_analyzer.findPeak(adc, channel);
        auto t2 = std::chrono::steady_clock::now();
        seconds_legacy += std::chrono::duration<double>(t1 - t0).count();
        seconds_mlr += std::chrono::duration<double>(t2 - t1).count() / 2.0;  // fit done twice
        output << legacy.found << ' ' << legacy.tick << ' ' << legacy.amplitude << ' '
               << legacy.peak_count << ' ' << legacy.primary_outside_signal_region << ' '
               << legacy.additional_outside_signal_region << " | "
               << peak.found << ' ' << peak.tick << ' ' << peak.amplitude << ' '
               << peak.peak_count << ' ' << peak.primary_outside_signal_region << ' '
               << peak.additional_outside_signal_region << " |";
        for (std::size_t j = 0; j < fit.positions.size(); ++j) {
            output << ' ' << fit.positions[j] << ':' << fit.amplitudes[j];
        }
        output << '\n';
        ++count;
    }
    std::cout << "dumped " << count << " waveforms; mean time per waveform: legacy "
              << 1e6 * seconds_legacy / std::max<std::size_t>(count, 1) << " us, mlr "
              << 1e6 * seconds_mlr / std::max<std::size_t>(count, 1) << " us\n";
    return 0;
}

}  // namespace

int main(int argc, char **argv)
{
    if (argc != 2 && argc != 5) {
        std::cerr << "usage: test_mlr_peak_finder INI [--dump IN OUT]\n";
        return 2;
    }
    const std::string ini = argv[1];
    const WaveformAnalyzer analyzer(ini);
    check(analyzer.peakAlgorithm() == PeakAlgorithm::Mlr, "INI selects algorithm = mlr");

    // Same intervals with the legacy finder: drop the [peak_finder] section.
    const auto tmp = std::filesystem::temp_directory_path()
        / ("test_mlr_peak_finder_" + std::to_string(::getpid()));
    std::filesystem::create_directories(tmp);
    std::string legacy_text;
    {
        std::ifstream input(ini);
        std::string line;
        bool skip = false;
        while (std::getline(input, line)) {
            if (!line.empty() && line[0] == '[') skip = line == "[peak_finder]";
            if (line.rfind("mlr_template", 0) == 0) continue;
            if (!skip) legacy_text += line + '\n';
        }
    }
    const WaveformAnalyzer legacy(writeIni(tmp, "legacy.ini", legacy_text));
    check(legacy.peakAlgorithm() == PeakAlgorithm::Legacy, "default algorithm is legacy");

    if (argc == 5) {
        const int status = dump(analyzer, legacy, argv[3], argv[4]);
        std::filesystem::remove_all(tmp);
        return status;
    }

    const unsigned int channel = 2080;
    const mlr::PulseTemplate &pulse = analyzer.mlrTemplate(channel);
    std::mt19937 rng(12345);

    // 1. single pulse: found at the true tick, amplitude within 2 %
    {
        const auto adc = synthesize(pulse, {{90, 2000.0}}, rng);
        const PeakSearchResult r = analyzer.findPeak(adc, channel);
        check(r.found && std::abs(r.tick - 90) <= 1, "single pulse: tick 90 +- 1 (got " + std::to_string(r.tick) + ")");
        check(std::abs(r.amplitude - 2000.0) < 40.0, "single pulse: amplitude 2000 +- 40 ADC (got " + std::to_string(r.amplitude) + ")");
        check(r.peak_count == 1 && !r.primary_outside_signal_region && !r.additional_outside_signal_region,
              "single pulse: one significant peak, not rejected");
    }
    // 2. well-separated pile-up of 800 ADC at tick 400 is flagged
    {
        const auto adc = synthesize(pulse, {{90, 3000.0}, {400, 800.0}}, rng);
        const PeakSearchResult r = analyzer.findPeak(adc, channel);
        check(r.additional_outside_signal_region && r.peak_count == 2, "pile-up 800 ADC at tick 400: flagged");
    }
    // 3. pile-up on the falling edge (tick 115, 25 ticks after the main peak)
    {
        const auto adc = synthesize(pulse, {{90, 2000.0}, {115, 800.0}}, rng);
        const PeakSearchResult r = analyzer.findPeak(adc, channel);
        const PeakSearchResult l = legacy.findPeak(adc, channel);
        check(r.additional_outside_signal_region, "pile-up 800 ADC at tick 115 (falling edge): flagged by MLR");
        std::cout << "   legacy on the same waveform: peaks=" << l.peak_count
                  << " additional_outside=" << l.additional_outside_signal_region << '\n';
    }
    // 4. pile-up below the threshold: 300 ADC < 500 ADC is not significant
    {
        const auto adc = synthesize(pulse, {{90, 2000.0}, {200, 300.0}}, rng);
        const mlr::Fit fit = analyzer.mlrFit(adc, channel);
        const PeakSearchResult r = analyzer.findPeak(adc, channel);
        bool resolved = false;
        for (std::size_t j = 0; j < fit.positions.size(); ++j) {
            resolved |= std::abs(fit.positions[j] - 200) <= 3 && std::abs(fit.amplitudes[j] - 300.0) < 40.0;
        }
        check(resolved, "pile-up 300 ADC at tick 200: resolved in the fit");
        check(!r.additional_outside_signal_region, "pile-up 300 ADC at tick 200: below threshold, not flagged");
    }
    // 5. primary outside the signal interval
    {
        const auto adc = synthesize(pulse, {{300, 2000.0}}, rng);
        const PeakSearchResult r = analyzer.findPeak(adc, channel);
        check(r.found && r.primary_outside_signal_region, "pulse at tick 300 only: primary outside");
    }
    // 6. noise only: nothing significant
    {
        const auto adc = synthesize(pulse, {}, rng);
        const PeakSearchResult r = analyzer.findPeak(adc, channel);
        check(!r.found && r.peak_count == 0, "noise only: no peak");
    }
    // 7. least squares reproduces exact amplitudes without noise
    {
        std::vector<double> y(1024, 3.0);
        for (int n = 0; n < 1024; ++n) {
            for (const Pulse p : {Pulse{90, 1500.0}, Pulse{180, 700.0}}) {
                const int q = n - p.tick + pulse.peak();
                if (q >= 0 && q < pulse.size()) y[static_cast<std::size_t>(n)] += p.amplitude * pulse.shape()[static_cast<std::size_t>(q)];
            }
        }
        const mlr::Fit fit = mlr::solveAmplitudes(y, pulse, {90, 180});
        check(std::abs(fit.offset - 3.0) < 1e-6 && std::abs(fit.amplitudes[0] - 1500.0) < 1e-6
              && std::abs(fit.amplitudes[1] - 700.0) < 1e-6, "least squares: exact x0, x1, x2");
        const mlr::Fit full = mlr::fitWaveform(y, pulse, 1.0, analyzer.mlrConfig());
        check(full.positions == std::vector<int>({90, 180}), "noise-free fit: positions 90 and 180");
    }
    // 8. configuration errors
    {
        const std::string missing = writeIni(tmp, "missing.ini",
            "[peak_finder]\nalgorithm = mlr\n[channel_2080]\nsignal = 50:110\nnoise = 0:50\n");
        const WaveformAnalyzer no_template(missing);
        bool threw = false;
        try {
            no_template.findPeak(synthesize(pulse, {{90, 2000.0}}, rng), 2080);
        } catch (const std::runtime_error &) {
            threw = true;
        }
        check(threw, "algorithm = mlr without mlr_template: error");
        bool bad_key = false;
        try {
            WaveformAnalyzer(writeIni(tmp, "bad.ini", "[peak_finder]\nalgorithm = fancy\n"));
        } catch (const std::runtime_error &) {
            bad_key = true;
        }
        check(bad_key, "unknown algorithm: error");
        bool bad_template = false;
        try {
            std::ofstream(tmp / "zero.txt") << "0\n0\n0\n";
            mlr::PulseTemplate::load((tmp / "zero.txt").string());
        } catch (const std::runtime_error &) {
            bad_template = true;
        }
        check(bad_template, "all-zero template: error");
    }
    // 9. speed
    {
        std::vector<std::vector<short>> waveforms;
        for (int i = 0; i < 2000; ++i) waveforms.push_back(synthesize(pulse, {{90, 2000.0}, {300 + i % 400, 600.0}}, rng));
        const auto t0 = std::chrono::steady_clock::now();
        std::size_t flagged = 0;
        for (const auto &adc : waveforms) flagged += analyzer.findPeak(adc, channel).additional_outside_signal_region;
        const auto t1 = std::chrono::steady_clock::now();
        for (const auto &adc : waveforms) flagged += legacy.findPeak(adc, channel).additional_outside_signal_region;
        const auto t2 = std::chrono::steady_clock::now();
        std::cout << "   time per waveform: mlr "
                  << 1e6 * std::chrono::duration<double>(t1 - t0).count() / waveforms.size() << " us, legacy "
                  << 1e6 * std::chrono::duration<double>(t2 - t1).count() / waveforms.size() << " us\n";
        check(flagged > 0, "speed loop ran");
    }

    std::filesystem::remove_all(tmp);
    std::cout << (failures ? "FAILED: " + std::to_string(failures) : std::string("all checks passed")) << '\n';
    return failures ? 1 : 0;
}
