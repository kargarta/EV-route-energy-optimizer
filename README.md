# EV Route Energy Optimizer (MATLAB)

## Overview

A MATLAB implementation of a Monte Carlo–based optimizer that computes energy-efficient speed profiles for a given 3D route. The code models vehicle dynamics, aerodynamic and rolling losses, motor efficiency (lookup tables), and optional regenerative braking to produce a speed profile that minimizes battery energy consumption for an electric vehicle.

## Features

* Monte Carlo simulated-annealing optimizer with progressive halving of segments
* Motor efficiency modeling via configurable lookup tables and selectable interpolation methods
* Sub-segmentation of long routes for scalable optimization and improved convergence
* Utilities to generate straight or Gaussian routes and to load geodetic route files (CSV: latitude, longitude, elevation)
* Plotting of speed, acceleration, power, energy, state of charge, and export of time vs cumulative energy CSV
* Configurable vehicle and optimizer parameters in a single place (`set_parameters`)

## Repository name (suggestion)

`ev-route-energy-optimizer-matlab`

## Requirements

* MATLAB (tested on R2018a and later)
* No external toolboxes required. Replace deprecated functions if necessary when using newer MATLAB releases

## Files and main functions

* `energy_optimization_20180702` — wrapper; runs example cases when called without inputs
* `energy_optimization` — top-level orchestrator for optimization, logging, and plotting
* `set_parameters` — vehicle and optimizer parameter definitions
* `optimize_route` — divides route into subsegments and coordinates subsegment optimization
* `init_optimizer` — initialization and efficiency map setup
* `optimize_and_halve` — runs Monte Carlo optimization with progressive halving
* `monte_carlo` — inner Monte Carlo perturbation loop with Metropolis acceptance
* `energy_needed`, `energy_needed2` — energy evaluation routines
* `get_efficiency`, `get_efficiency_fun1..4`, `efficiency_init` — motor efficiency models and helper routines
* `get_route_straight`, `get_route_gaussian`, `get_route_file` — route generators and loader
* `draw_graphs`, `get_routev_energy` — visualization and export utilities
* helper utilities: `segment_range`, `segment_halve`, `evaluate_segment_constants`, `subtightplot`, `sfigure`, `efficiency_plot`

## Quick start / Examples

1. Add repository folder to MATLAB path.
2. Run example cases embedded in wrapper:

```matlab
energy_optimization_20180702();
```

3. Optimize a straight 2.5 km route with 5% grade:

```matlab
route = get_route_straight(2500, 5, 100);   % distance (m), grade %, points
routev_opt = energy_optimization(route);
```

4. Optimize using a route file (CSV columns: latitude, longitude, elevation):

```matlab
route = get_route_file('Road_Profile.csv');
routev_opt = energy_optimization(route(100:200,:));
```

## Input / Output

* Input route `routev`:

  * 3 columns: `[x y z]` coordinates in meters. A default initial speed profile is created automatically.
  * 4 columns: `[x y z v]` where `v` is initial speed at each node in m/s.
  * Rows must be ordered points along the path.
* Outputs:

  * Returned matrix `routev_optimized` with columns `[x y z v]`
  * Files produced when `print_save_flag` is true:

    * `mc-result-<timestamp>.txt` — diary log
    * `mc-result-<timestamp>.pdf` — saved plots
    * `Energy_Time.csv` — time vs cumulative energy (produced by `draw_graphs`)

## Configuration

Edit `set_parameters` to adjust:

* Vehicle properties: mass, drag coefficient, tire radius, rolling resistance
* Powertrain parameters: gear ratio, motor inertia, regeneration efficiency
* Battery: capacity and initial state of charge
* Monte Carlo optimizer: `dv_max`, `iters_per_sample`, `segment_iters_per_sample`, temperature schedule, acceleration limits `a_min` and `a_max`
  Recommended parameter changes require careful verification of units

## How it works (concise)

1. Route coordinates and initial speed profile are loaded and segment constants are evaluated.
2. Route is divided into overlapping subsegments. Each subsegment is optimized independently using Monte Carlo perturbations of sample speeds with Metropolis acceptance.
3. Progressive halving increases spatial resolution where needed.
4. If multiple subsegments were processed, a final global optimization pass is performed on the stitched result.
5. Energy, power, motor torque, rpm, efficiency, and SOC are computed for visualization and export.

## Notes and caveats

* The Monte Carlo process is stochastic. Results will vary between runs unless a fixed random seed is enforced.
* Acceleration limits are enforced to keep profiles physically plausible.
* Motor efficiency is approximated via lookup tables. Users may update `efficiency.map` to reflect a different motor or inverter.
* `csvread` is used in `get_route_file`. Replace with `readmatrix` or `readtable` for modern MATLAB compatibility and to handle variable CSV formats.

## Suggested improvements

* Add deterministic-run option via RNG seed control for reproducibility.
* Replace deprecated IO functions and modernize MATLAB compatibility.
* Vectorize performance-critical loops such as those in `energy_needed2` and `get_efficiency_fun1`.
* Add unit tests and a small CLI wrapper for batch processing.

## Contributing

1. Fork the repository and create a feature branch: `git checkout -b feature/your-feature`.
2. Implement changes and add tests where appropriate.
3. Submit a pull request describing changes, rationale, and testing performed.

## License

Suggested license: MIT. Update as required for your project policy.

## Contact

Open an issue in the repository with a reproducible example, MATLAB version, and a short description of the problem or enhancement request.

---

Copy and paste the above content into a `README.md` file at the repository root. Adjust configuration notes, examples, or license text to match project preferences.
