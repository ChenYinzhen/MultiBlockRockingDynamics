# Multi-Block Rocking Dynamics Solver

This repository contains a compact MATLAB implementation of the dynamic
response solver for multi-block arced rigid-block rocking assemblies under
horizontal and optional vertical base acceleration.

The package is intended as a standalone release of the numerical simulation
part of the research code. It does not include nonlinear post-processing,
parameter scans, Poincare maps, CATSA/SNRA workflows, Floquet analysis,
Lyapunov analysis, manuscript files, or generated results.

## Reference

The model formulation follows:

Chen, Y., Jia, M., Milani, G., and Lu, D. (2026). "Dynamics of Multi-Block
Rocking Assemblies." *Earthquake Engineering & Structural Dynamics*.
https://doi.org/10.1002/eqe.70196

Please cite this paper if you use or adapt the solver in academic work.

## Requirements

- MATLAB R2025a was used for the packaged smoke test.
- The code uses standard MATLAB ODE solvers (`ode45` and optionally
  `ode15s`) and does not require additional toolboxes for the example.

## Quick Start

From the package root, run:

```matlab
run_three_block_dynamic_response_example
```

The example script:

1. adds the local `Dynamic_Response` folder to the MATLAB path;
2. defines a representative three-block arced rigid-block assembly;
3. selects either harmonic excitation or the included recorded ground motion;
4. calls the dynamic-response solver;
5. prints an input preview, labeled simulation-stage logs, and a final
   response summary;
6. plots normalized rotations;
7. optionally prints comparison checks for vertical input, Jacobian method,
   and Coriolis/centrifugal settings.

The packaged default is a bidirectional harmonic example with post-excitation
free vibration. At the top of the script, adjust:

```matlab
excitation_type = 'harmonic';        % 'harmonic' or 'ground_motion'
excitation_direction = 'bidirectional'; % 'horizontal' or 'bidirectional'
run_free_vibration = true;           % true or false
free_vibration_duration_multiple = 1;
harmonic_vertical_to_horizontal_ratio = 0.10;

run_vertical_input_check = true;
run_jacobian_comparison = true;
run_coriolis_comparison = true;
```

For bidirectional harmonic excitation, the vertical amplitude is set to 10%
of the horizontal amplitude by default. Set `excitation_type = 'ground_motion'`
to use the included `GM_El_H.txt` and `GM_El_V.txt` records, which are
one-column horizontal and vertical acceleration histories in units of `g`; the
example converts them to `m/s^2` before simulation.

When `run_free_vibration` is true, the example continues the simulation after
the excitation ends. `free_vibration_duration_multiple` sets this extension as
a multiple of the excitation duration. This option can be used with either
harmonic or recorded excitation.

With free vibration enabled, the response plot marks the excitation-ending time
with a thin gray dashed vertical line. Excitation-stage responses are drawn as
solid lines and free-vibration responses as dashed lines with matching block
colors.

When `run_vertical_input_check` is true and the selected direction is
`bidirectional`, the example also runs a horizontal-only reference case by
setting the same record's vertical component to zero. The final report prints
the resulting response difference so users can verify that the vertical input is
being passed into the equation of motion.

For routine single-case runs, set the comparison flags to `false` to run only
the default simulation.

## Main API

Build the static block parameters:

```matlab
block = dr_build_block_static(block_inputs);
```

Generate a harmonic input record:

```matlab
ground_motion = dr_generate_harmonic_ground_motion(harmonic_inputs);
```

Run the simulation:

```matlab
[time_out, response_raw_out, response_norm_out, events_summary] = ...
    dr_simulate_rocking_response(block, ground_motion, sim_options);
```

## Inputs

`block_inputs` defines the assembly geometry, mass density, restoring
stiffness, damping targets, and fixed-point distance:

- `g`: gravitational acceleration.
- `rho`: block density vector.
- `B`, `H`: block width and height vectors.
- `k0`: restoring stiffness scale.
- `ksi`: two target damping ratios used to compute Rayleigh coefficients.
- `damping_modes`: two modal indices used with `ksi`.
- `FP`: horizontal fixed-point distance multiplier.
- `init_start_position`, `init_angle`: optional initial tilted configuration.

`harmonic_inputs` defines the base excitation:

- `amplitude_ratio`: horizontal acceleration amplitude divided by `g`.
- `omega`: circular frequency in rad/s.
- `dt`: stored input time step for records and plotting.
- `n_cycles`: number of forcing cycles.
- `phase`: optional horizontal phase.
- `vertical_ratio`: optional vertical acceleration amplitude divided by `g`.
- `vertical_phase`: optional vertical phase.

For recorded ground motions, provide a structure with:

- `time_series`: record time vector.
- `ugx`, `ugz`: horizontal and vertical accelerations in `m/s^2`.
- `type = 'recorded'` and `evaluation_mode = 'sampled'`.

`sim_options` controls numerical integration:

- `duration_multiple`: free-vibration duration after excitation, as a
  multiple of the excitation duration.
- `rel_tol`, `abs_tol`, `max_step`: ODE tolerances and maximum step size.
- `ode_solver`: `ode45` or `ode15s`.
- `use_coriolis_term`: whether to include the finite-difference Coriolis term.
- `jacobian_method`: `analytic` or `finite_difference`.
- `energy_threshold_ratio`: optional free-vibration stopping threshold.
- `run_label`: optional text label used in command-window progress messages.
- `q0`, `q_dot0`, or `initial_state`: optional initial conditions.

For larger analyses, the recommended efficient settings are:

```matlab
sim_options.jacobian_method = 'analytic';
sim_options.use_coriolis_term = false;
```

The example reuses the default run as the baseline, then prints comparisons
against the horizontal-only reference case, finite-difference Jacobians, and
enabled Coriolis/centrifugal terms so users can inspect the effect for the
selected case.

## Outputs

- `time_out`: simulation time vector.
- `response_raw_out`: full state history `[q, q_dot]`.
- `response_norm_out`: normalized rotations `theta/theta_c`.
- `events_summary`: detected motion-limit events, including event times,
  states, and event indices.

## Function Overview

- `dr_build_block_static`: validates geometry and computes static mass,
  inertia, damping, restoring, anchor, and initial-state quantities.
- `dr_generate_harmonic_ground_motion`: creates a harmonic acceleration input
  structure compatible with the solver.
- `dr_interpolate_ground_motion`: evaluates sampled or analytic ground
  acceleration at ODE query times.
- `dr_update_block_kinematics`: updates centroid, corner, contact, spring, and
  lever-arm geometry for the current generalized rotations.
- `dr_compute_centroid_jacobian`: computes centroid Jacobians using analytic
  or finite-difference methods.
- `dr_equation_of_motion`: assembles the Lagrange-equation right-hand side.
- `dr_event_check`: stops integration at normalized rotation or lever-arm
  motion limits.
- `dr_compute_energy`: computes kinetic plus relative potential energy for
  free-vibration termination checks.
- `dr_simulate_rocking_response`: integrates the full dynamic response and
  returns the standard output interface.

## Scope and Limitations

This package focuses on deterministic dynamic response simulation. It is not
a complete nonlinear-analysis workflow and does not classify response types or
produce engineering safety maps by itself. Users who extend it should document
any added post-processing assumptions, convergence checks, and validation
settings.

## License

This project is released under the MIT License.
