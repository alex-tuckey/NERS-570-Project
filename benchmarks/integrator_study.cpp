// Task A3: integrator performance and numerical vs input uncertainty.
//
// Usage:
//   integrator_study [outdir]           run the full study, write CSVs to outdir (default ".")
//   integrator_study profile <name>     run only a Monte Carlo workload with one integrator
//                                       (rk4, bdf2 or sdc), for use with a profiler
//
// Part 1 (cost vs accuracy): the same set of sampled inputs is solved by every
// integrator at several step sizes dN. Error is measured against the exact
// Paris-law solution and cost is wall time per solve.
//
// Part 2 (uncertainty breakdown): compares the spread in N_f caused by each
// random input with the numerical errors (integrator error and Monte Carlo
// sampling error).

#include "crackgrowth/IntegratorFactory.hpp"
#include "crackgrowth/ParisCrackModel.hpp"
#include "montecarlo/sampler.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <initializer_list>
#include <string>
#include <vector>

using namespace crackgrowth;

namespace
{
    constexpr double       kACrit = 2.0e-3;   // [m]
    constexpr unsigned int kSeed  = 12345;

    // Nominal values (centre of each input distribution)
    constexpr double kM0  = 3.0;
    constexpr double kA00 = 100.0e-6;         // median of the a0 lognormal
    constexpr double kDS0 = 350.0;

    double cFromLine(double m, double noise) { return std::pow(10.0, -6.843 - 1.253 * m + noise); }

    MaterialProperties toProps(double C, double m, double a0, double dS)
    {
        MaterialProperties p;
        p.C = C; p.m = m; p.Y = 1.0; p.deltaSigma = dS; p.a0 = a0; p.aCrit = kACrit;
        return p;
    }

    MaterialProperties toProps(const montecarlo::Sample& s) { return toProps(s.C, s.m, s.a0, s.dS); }

    std::vector<montecarlo::Sample> drawSamples(std::size_t n)
    {
        montecarlo::Sampler sampler(kSeed);
        std::vector<montecarlo::Sample> out;
        out.reserve(n);
        for (std::size_t i = 0; i < n; ++i) out.push_back(sampler.sample());
        return out;
    }

    struct Summary { double mean, std, p5, median, p95; };

    Summary summarize(std::vector<double> x)
    {
        const double n = static_cast<double>(x.size());
        double mean = 0.0;
        for (double v : x) mean += v;
        mean /= n;
        double var = 0.0;
        for (double v : x) var += (v - mean) * (v - mean);
        std::sort(x.begin(), x.end());
        auto pct = [&](double q) { return x[static_cast<std::size_t>(q * (n - 1.0))]; };
        return {mean, std::sqrt(var / (n - 1.0)), pct(0.05), pct(0.5), pct(0.95)};
    }

    // ------------------------------------------------------------------
    // Part 1: cost vs accuracy
    // ------------------------------------------------------------------
    void costVsAccuracy(const std::string& outdir)
    {
        constexpr std::size_t kN = 2000;
        const auto samples = drawSamples(kN);

        std::vector<double> exact;
        for (const auto& s : samples) exact.push_back(ParisCrackModel(toProps(s)).exactCyclesToFailure());

        std::ofstream csv(outdir + "/A3_cost_accuracy.csv");
        csv << "integrator,dN,mean_steps,us_per_solve,mean_rel_err,max_rel_err,failed\n";
        std::printf("\nPart 1: cost vs accuracy (%zu samples, same inputs for every integrator)\n", kN);
        std::printf("%-6s %6s %10s %12s %14s %14s %7s\n",
                    "method", "dN", "steps", "us/solve", "mean rel err", "max rel err", "failed");

        for (const auto& name : availableIntegrators())
        {
            for (double dN : {1000.0, 500.0, 200.0, 100.0, 50.0, 20.0, 10.0})
            {
                auto integrator = makeIntegrator(name);
                double errSum = 0.0, errMax = 0.0, steps = 0.0, us = 1.0e300;
                std::size_t ok = 0, failed = 0;

                // Time 3 repeats and keep the fastest, to reduce timing noise
                for (int rep = 0; rep < 3; ++rep)
                {
                    errSum = 0.0; errMax = 0.0; steps = 0.0; ok = 0; failed = 0;
                    const auto t0 = std::chrono::steady_clock::now();
                    for (std::size_t i = 0; i < kN; ++i)
                    {
                        const ParisCrackModel model(toProps(samples[i]));
                        try
                        {
                            const SolveResult r = integrator->solveToCritical(model, samples[i].a0, kACrit, dN);
                            const double err = std::abs(r.cyclesToFailure - exact[i]) / exact[i];
                            errSum += err;
                            errMax = std::max(errMax, err);
                            steps += static_cast<double>(r.steps);
                            ++ok;
                        }
                        catch (const std::exception&) { ++failed; }
                    }
                    const auto t1 = std::chrono::steady_clock::now();
                    us = std::min(us, std::chrono::duration<double, std::micro>(t1 - t0).count() / static_cast<double>(kN));
                }

                const double okD = static_cast<double>(std::max<std::size_t>(ok, 1));
                std::printf("%-6s %6.0f %10.1f %12.2f %14.3e %14.3e %7zu\n",
                            name.c_str(), dN, steps / okD, us, errSum / okD, errMax, failed);
                csv << name << ',' << dN << ',' << steps / okD << ',' << us << ','
                    << errSum / okD << ',' << errMax << ',' << failed << '\n';
            }
        }
    }

    // ------------------------------------------------------------------
    // Part 2: numerical vs input uncertainty
    // ------------------------------------------------------------------
    void uncertaintyBreakdown(const std::string& outdir)
    {
        constexpr std::size_t kN = 20000;
        constexpr double kDN = 100.0;
        const auto samples = drawSamples(kN);
        auto rk4 = makeIntegrator("rk4");

        // Run one case: 'pick' builds the properties for sample s, holding the
        // other inputs at their nominal values.
        auto run = [&](auto pick) {
            std::vector<double> nf;
            nf.reserve(kN);
            for (const auto& s : samples)
            {
                const MaterialProperties p = pick(s);
                nf.push_back(rk4->solveToCritical(ParisCrackModel(p), p.a0, kACrit, kDN).cyclesToFailure);
            }
            return summarize(nf);
        };
        // Noise part of log10(C), recovered from the sample
        auto noiseOf = [](const montecarlo::Sample& s) { return std::log10(s.C) + 6.843 + 1.253 * s.m; };

        struct Row { std::string label; Summary s; };
        std::vector<Row> rows;
        rows.push_back({"all inputs", run([](const auto& s) { return toProps(s); })});
        rows.push_back({"m only (C follows the line)",
                        run([](const auto& s) { return toProps(cFromLine(s.m, 0.0), s.m, kA00, kDS0); })});
        rows.push_back({"C scatter only",
                        run([&](const auto& s) { return toProps(cFromLine(kM0, noiseOf(s)), kM0, kA00, kDS0); })});
        rows.push_back({"a0 only",
                        run([](const auto& s) { return toProps(cFromLine(kM0, 0.0), kM0, s.a0, kDS0); })});
        rows.push_back({"stress range only",
                        run([](const auto& s) { return toProps(cFromLine(kM0, 0.0), kM0, kA00, s.dS); })});

        double sumVar = 0.0;
        for (std::size_t i = 1; i < rows.size(); ++i) sumVar += rows[i].s.std * rows[i].s.std;

        // Integrator error at the step size used for Monte Carlo
        struct NumRow { std::string name; double meanCycles, maxCycles, meanRel; };
        std::vector<NumRow> num;
        constexpr std::size_t kNumN = 2000;
        for (const auto& name : availableIntegrators())
        {
            auto integrator = makeIntegrator(name);
            double sumC = 0.0, maxC = 0.0, sumR = 0.0;
            for (std::size_t i = 0; i < kNumN; ++i)
            {
                const MaterialProperties p = toProps(samples[i]);
                const ParisCrackModel model(p);
                const double exact = model.exactCyclesToFailure();
                const double err = std::abs(integrator->solveToCritical(model, p.a0, kACrit, kDN).cyclesToFailure - exact);
                sumC += err; maxC = std::max(maxC, err); sumR += err / exact;
            }
            num.push_back({name, sumC / kNumN, maxC, sumR / kNumN});
        }

        const Summary& all = rows[0].s;
        const double seMean   = all.std / std::sqrt(static_cast<double>(kN));
        const double seMedian = 1.2533 * seMean;   // large-sample approx.

        std::ofstream csv(outdir + "/A3_uncertainty.csv");
        csv << "source,std_cycles,p5,median,p95,share_of_input_variance\n";
        std::printf("\nPart 2: uncertainty breakdown (%zu samples, RK4, dN = %.0f)\n", kN, kDN);
        std::printf("%-30s %10s %10s %10s %10s %8s\n", "source", "std", "p5", "median", "p95", "share");
        for (std::size_t i = 0; i < rows.size(); ++i)
        {
            const auto& r = rows[i];
            const double share = (i == 0) ? 1.0 : r.s.std * r.s.std / sumVar;
            std::printf("%-30s %10.0f %10.0f %10.0f %10.0f %7.1f%%\n",
                        r.label.c_str(), r.s.std, r.s.p5, r.s.median, r.s.p95, 100.0 * share);
            csv << r.label << ',' << r.s.std << ',' << r.s.p5 << ',' << r.s.median << ',' << r.s.p95 << ','
                << share << '\n';
        }
        std::printf("(sum of one-at-a-time variances / total variance = %.3f)\n", sumVar / (all.std * all.std));

        std::printf("\nNumerical error (cycles)\n");
        std::printf("%-30s %12.2f\n", "MC sampling error of mean", seMean);
        std::printf("%-30s %12.2f\n", "MC sampling error of median", seMedian);
        csv << "MC sampling error of mean," << seMean << ",,,,\n";
        csv << "MC sampling error of median," << seMedian << ",,,,\n";
        for (const auto& n : num)
        {
            std::printf("%-30s mean %10.3g  max %10.3g  (mean rel %.2e)\n",
                        (n.name + " integrator error").c_str(), n.meanCycles, n.maxCycles, n.meanRel);
            csv << n.name << " integrator error (mean)," << n.meanCycles << ",,,,\n";
        }
    }

    void profileWorkload(const std::string& name)
    {
        constexpr std::size_t kN = 20000;
        const auto samples = drawSamples(kN);
        auto integrator = makeIntegrator(name);
        double total = 0.0;
        for (const auto& s : samples)
            total += integrator->solveToCritical(ParisCrackModel(toProps(s)), s.a0, kACrit, 100.0).cyclesToFailure;
        std::printf("%s: mean N_f = %.0f over %zu samples\n", name.c_str(), total / kN, kN);
    }
}

int main(int argc, char** argv)
{
    const std::vector<std::string> args(argv + 1, argv + argc);
    if (args.size() == 2 && args[0] == "profile")
    {
        profileWorkload(args[1]);
        return 0;
    }
    const std::string outdir = args.empty() ? "." : args[0];
    costVsAccuracy(outdir);
    uncertaintyBreakdown(outdir);
    return 0;
}
