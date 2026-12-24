# Experiment 127 — Independent pilot budgets for area-light sampling

An independent pilot selects a fixed production sample count. We compare this design with the sequential stopping rules in Experiment 122 and with fixed counts matched to each design's expected sample cost. The model is the bounded 3D diffuse area-light integral from Experiment 115, with four projected circular shadows. All reported costs count integrand evaluations, including pilot evaluations.

## Method

Uniformly sample the rectangular light. The score is zero inside the projected disk and otherwise equals the diffuse geometry factor times light area. It lies in `[0, area/(π h²)]`. The reference integrates the smooth factor analytically in one coordinate and uses adaptive Simpson integration in the other, splitting at disk intersections. `ref_diff` compares two quadrature tolerances and is a numerical check, not a rigorous error bound.

For each pilot size 64, 512 or 2048, use its sample variance `s²` to set `n = clamp(ceil(1.96² s² / ε²), 32, 32768)`. Generate a fresh independent production stream of exactly `n` samples. The pilot is excluded from the estimate and interval. Conditional on the pilot, the production mean is unbiased and the observations are iid. Consequently the unconditional mean is unbiased as well. This does not ensure normal-interval coverage or the requested precision. The normal radius is `1.96 sqrt(s²/n)` and the fixed-sample empirical Bernstein radius is `sqrt(2 s² log(4/δ)/n) + 7 R log(4/δ)/(3(n−1))`, with `δ=0.05` and range `R`. The latter is valid conditionally and unconditionally under the bounded iid model, but can be very wide. Intervals are intersected with `[0,R]`.

Sequential rules inspect dyadic counts from 32 to 32768. The normal rule stops when its radius reaches ε; the Bernstein rule uses `δ_k=0.05/[(k+1)(k+2)]`, making the union-bound coverage valid across checkpoints. Both stop at the cap if needed and mark an unmet radius target. Sequential rules share a stream for comparison. Their nominal cost counts samples used by each rule separately.

For each shadow, 10,000 independent calibration trials estimate each method's expected cost. Round this to an integer for the corresponding fixed baseline. The 1,000 validation trials use separate seeds. Fixed baseline budgets include no pilot cost. Calibration is experimental overhead, reported separately as `calibration_evaluations`, and is not charged to any individual method. Cost matching is approximate, particularly for rare visibility. Each method has its own production stream; normal and Bernstein intervals for the same fixed or pilot production data are paired.

## Results

The full results are in `results/exp127-summary.txt` and per-trial records in `results/exp127-trials.csv`. Coverage counts are out of 1,000 independent validation trials. For the nearly occluded case (radius 1.82, ε = 0.0001), the reference is about `3.2431e−5`.

| Method | Mean total evaluations | Normal coverage | RMSE |
|---|---:|---:|---:|
| Sequential normal | 101 | 9/1000 | 3.25e−5 |
| Pilot 64 | 391 | 9/1000 | 2.72e−4 |
| Pilot 512 | 2417 | 91/1000 | 3.16e−4 |
| Pilot 2048 | 4219 | 247/1000 | 3.17e−4 |
| Fixed for pilot 2048 | 4046 | 575/1000 | 3.77e−5 |

The pilot-selected normal intervals still miss rare contributions frequently. Low observed bias is compatible with large variance from rare high scores. The fixed baseline avoids the random underallocation of the pilot rule, though its normal interval also undercovers here. Empirical Bernstein intervals cover 1000/1000 in these pilot runs and are often much wider than ε. The sequential Bernstein rule reaches the cap in this case. Neither observed coverage nor a small observed error proves a guarantee. The reported `within_eps` counts actual errors within ε and `radius_within_eps` counts untruncated radii within ε.

## Reproduce

Build the repository's CMake target `exp127` in Release mode and run it from the repository root. The executable writes the trial CSV and prints the summary. For example, with a single-configuration generator run `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release`, `cmake --build build --target exp127`, then `./build/exp127` (the binary location depends on the generator). Redirect stdout to `experiments/127-pilot-light-budgets/results/exp127-summary.txt` to regenerate the summary. The CSV is overwritten. The experiment uses `mt19937_64` with mixed deterministic seeds. Different C++ libraries can differ in evaluation order of function arguments, so exact trial records may vary across compilers.

See Experiments 115 and 122 for the bounded model and stopping comparison. The empirical Bernstein inequality follows [Maurer and Pontil, 2009](https://arxiv.org/abs/0907.3740). It assumes iid bounded observations and a predetermined sample count, or a separately selected count independent of production data.
