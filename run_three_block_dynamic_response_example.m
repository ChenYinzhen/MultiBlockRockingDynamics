%RUN_THREE_BLOCK_DYNAMIC_RESPONSE_EXAMPLE Example dynamic simulation.
%
% This script runs a three-block arced rigid-block rocking simulation under
% either harmonic excitation or a recorded ground motion. It uses only the
% functions in the local Dynamic_Response folder. Optional diagnostic checks
% reuse the default run as the baseline to avoid repeated calculations.

clear; clc;

project_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(project_dir, 'Dynamic_Response'));

%% User settings.
excitation_type = 'harmonic';      % 'harmonic' or 'ground_motion'
excitation_direction = 'bidirectional'; % 'horizontal' or 'bidirectional'
run_free_vibration = true;             % true or false
free_vibration_duration_multiple = 1;   % relative to excitation duration
harmonic_vertical_to_horizontal_ratio = 0.10;

run_vertical_input_check = true;
run_jacobian_comparison = true;
run_coriolis_comparison = true;

%% Define a representative three-block assembly.
block_inputs = struct();
block_inputs.g = 9.81;
block_inputs.damping_modes = [1, 2];
block_inputs.rho = [530.0, 530.0, 530.0];
block_inputs.B = [3.0, 2.5, 2.0];
block_inputs.H = [6.0, 5.0, 4.0];
block_inputs.k0 = 15;
block_inputs.ksi = [0.10, 0.10];
block_inputs.FP = 4;

block = dr_build_block_static(block_inputs);

%% Build excitation.
switch lower(excitation_type)
    case 'harmonic'
        harmonic_inputs = struct();
        harmonic_inputs.amplitude_ratio = 0.10;
        harmonic_inputs.omega = 1.20 * block.omega_1;
        harmonic_inputs.dt = 0.01;
        harmonic_inputs.n_cycles = 8;
        harmonic_inputs.phase = 0;
        harmonic_inputs.vertical_ratio = 0;

        if is_bidirectional(excitation_direction)
            harmonic_inputs.vertical_ratio = ...
                harmonic_vertical_to_horizontal_ratio * harmonic_inputs.amplitude_ratio;
            harmonic_inputs.vertical_phase = harmonic_inputs.phase;
        end

        ground_motion = dr_generate_harmonic_ground_motion(harmonic_inputs);

    case 'ground_motion'
        record_options = struct();
        record_options.dt = 0.01;
        record_options.scale_factor = 1.0;
        record_options.acceleration_unit = 'g';
        record_options.horizontal_file = fullfile(project_dir, 'GM_El_H.txt');
        record_options.vertical_file = fullfile(project_dir, 'GM_El_V.txt');
        record_options.use_vertical = is_bidirectional(excitation_direction);

        ground_motion = build_recorded_ground_motion(record_options, block_inputs.g);

    otherwise
        error('Unknown excitation_type: %s. Use harmonic or ground_motion.', excitation_type);
end

%% Run the main dynamic simulation.
sim_options = struct();
sim_options.duration_multiple = ...
    double(run_free_vibration) * free_vibration_duration_multiple;
sim_options.rel_tol = 1e-6;
sim_options.abs_tol = 1e-8;
sim_options.max_step = 0.02;
sim_options.ode_solver = 'ode45';
sim_options.use_coriolis_term = false;
sim_options.jacobian_method = 'analytic';

print_example_preview(excitation_type, excitation_direction, block, ground_motion, sim_options);

main_options = sim_options;
main_options.run_label = 'default response: analytic Jacobian, Coriolis/centrifugal disabled';

[time_out, response_raw_out, response_norm_out, events_summary] = ...
    dr_simulate_rocking_response(block, ground_motion, main_options);

main_result = build_result(time_out, response_raw_out, response_norm_out, events_summary);

%% Optional numerical diagnostic comparisons.
diagnostic_count = 0;
diagnostic_labels = cell(1, 3);
diagnostic_comparisons = cell(1, 3);

if run_vertical_input_check && is_bidirectional(excitation_direction)
    horizontal_only_ground_motion = remove_vertical_component(ground_motion);
    options_horizontal_only = sim_options;
    options_horizontal_only.run_label = 'Vertical input check: horizontal only';

    horizontal_only_result = run_case(block, horizontal_only_ground_motion, options_horizontal_only);
    diagnostic_count = diagnostic_count + 1;
    diagnostic_labels{diagnostic_count} = ...
        'Vertical input check: selected bidirectional vs horizontal-only';
    diagnostic_comparisons{diagnostic_count} = ...
        compute_response_comparison(main_result, horizontal_only_result);
end

if run_jacobian_comparison
    options_finite_difference = sim_options;
    options_finite_difference.jacobian_method = 'finite_difference';
    options_finite_difference.run_label = 'Jacobian check: finite_difference';

    finite_difference_result = run_case(block, ground_motion, options_finite_difference);
    diagnostic_count = diagnostic_count + 1;
    diagnostic_labels{diagnostic_count} = 'Jacobian method check: analytic vs finite_difference';
    diagnostic_comparisons{diagnostic_count} = ...
        compute_response_comparison(main_result, finite_difference_result);
end

if run_coriolis_comparison
    options_with_coriolis = sim_options;
    options_with_coriolis.use_coriolis_term = true;
    options_with_coriolis.run_label = 'Coriolis/centrifugal check: enabled';
    with_coriolis_result = run_case(block, ground_motion, options_with_coriolis);
    diagnostic_count = diagnostic_count + 1;
    diagnostic_labels{diagnostic_count} = 'Coriolis/centrifugal check: disabled vs enabled';
    diagnostic_comparisons{diagnostic_count} = ...
        compute_response_comparison(main_result, with_coriolis_result);
end

%% Final report and plot.
print_final_report(main_result, diagnostic_labels(1:diagnostic_count), ...
    diagnostic_comparisons(1:diagnostic_count));

figure('Name', 'Three-block rocking dynamic response example', 'Color', 'w');
plot_response_history(time_out, response_norm_out, block, ground_motion, sim_options);
grid on;
xlabel('Time (s)');
ylabel('Normalized rotation, theta/theta_c');
title(sprintf('Three-block rocking response: %s, %s', ...
    excitation_type, excitation_direction), 'Interpreter', 'none');

function tf = is_bidirectional(excitation_direction)
    tf = strcmpi(excitation_direction, 'bidirectional') || ...
        strcmpi(excitation_direction, 'two_direction') || ...
        strcmpi(excitation_direction, 'horizontal_vertical');
end

function ground_motion = build_recorded_ground_motion(record_options, g)
    ah_g = read_column_record(record_options.horizontal_file);

    if record_options.use_vertical
        av_g = read_column_record(record_options.vertical_file);
    else
        av_g = zeros(size(ah_g));
    end

    if numel(ah_g) ~= numel(av_g)
        error('Horizontal and vertical ground-motion records must have the same number of samples.');
    end

    dt = record_options.dt;
    time_series = (0:numel(ah_g)-1)' * dt;
    scale_factor = record_options.scale_factor;

    switch lower(record_options.acceleration_unit)
        case 'g'
            unit_scale = g;
        case {'m/s^2', 'mps2'}
            unit_scale = 1.0;
        otherwise
            error('Unknown acceleration_unit: %s. Use g or m/s^2.', ...
                record_options.acceleration_unit);
    end

    ground_motion = struct();
    ground_motion.type = 'recorded';
    ground_motion.evaluation_mode = 'sampled';
    ground_motion.file_name_H = record_options.horizontal_file;
    ground_motion.file_name_V = record_options.vertical_file;
    ground_motion.dt = dt;
    ground_motion.scale_factor = scale_factor;
    ground_motion.time_series = time_series;
    ground_motion.ugx = scale_factor * unit_scale * ah_g(:);
    ground_motion.ugz = scale_factor * unit_scale * av_g(:);
    ground_motion.num_points = numel(time_series);
end

function values = read_column_record(file_path)
    if ~isfile(file_path)
        error('Ground-motion file not found: %s', file_path);
    end
    values = readmatrix(file_path);
    values = values(:);
    values = values(isfinite(values));
    if isempty(values)
        error('Ground-motion file is empty or invalid: %s', file_path);
    end
end

function result = run_case(block, ground_motion, sim_options)
    [time, raw, normed, events] = ...
        dr_simulate_rocking_response(block, ground_motion, sim_options);
    result = build_result(time, raw, normed, events);
end

function result = build_result(time, raw, normed, events)
    result = struct( ...
        'time', time, ...
        'raw', raw, ...
        'normed', normed, ...
        'events', events);
end

function ground_motion_horizontal_only = remove_vertical_component(ground_motion)
    ground_motion_horizontal_only = ground_motion;
    ground_motion_horizontal_only.ugz = zeros(size(ground_motion.ugx));
    ground_motion_horizontal_only.file_name_V = 'disabled_vertical_component';

    if isfield(ground_motion_horizontal_only, 'vertical_ratio')
        ground_motion_horizontal_only.vertical_ratio = 0;
    end
    if isfield(ground_motion_horizontal_only, 'vertical_mps2')
        ground_motion_horizontal_only.vertical_mps2 = 0;
    end
end

function print_example_preview(excitation_type, excitation_direction, block, ground_motion, sim_options)
    duration_multiple = get_option_value(sim_options, 'duration_multiple', 1);
    t_excitation_end = ground_motion.time_series(end);
    free_vibration_duration = duration_multiple * t_excitation_end;
    t_total_end = t_excitation_end + free_vibration_duration;

    fprintf('Three-block dynamic response simulation started.\n');
    fprintf('Excitation type: %s\n', excitation_type);
    fprintf('Excitation direction: %s\n', excitation_direction);
    fprintf('Blocks: %d\n', block.n);
    fprintf('Samples (input excitation): %d\n', numel(ground_motion.time_series));
    fprintf('Excitation duration: %.4f s\n', t_excitation_end);
    fprintf('Peak |horizontal acceleration|: %.4g m/s^2 (%.4g g)\n', ...
        max(abs(ground_motion.ugx)), max(abs(ground_motion.ugx)) / block.g);
    fprintf('Peak |vertical acceleration|: %.4g m/s^2 (%.4g g)\n', ...
        max(abs(ground_motion.ugz)), max(abs(ground_motion.ugz)) / block.g);
    if free_vibration_duration > 0
        fprintf('Free vibration duration: %.4f s\n', free_vibration_duration);
    end
    fprintf('Final time (planned): %.4f s\n\n', t_total_end);
end

function plot_response_history(time_out, response_norm_out, block, ground_motion, sim_options)
    t_excitation_end = ground_motion.time_series(end);
    duration_multiple = get_option_value(sim_options, 'duration_multiple', 0);
    has_free_vibration = duration_multiple > 0 && time_out(end) > t_excitation_end;
    response_line_width = 1.6;

    ax = gca;
    hold(ax, 'on');

    if ~has_free_vibration
        plot(time_out, response_norm_out, 'LineWidth', response_line_width);
    else
        excitation_idx = time_out <= t_excitation_end;
        free_vibration_idx = time_out >= t_excitation_end;
        colors = colororder(ax);
        legend_handles = gobjects(1, block.n);

        for i_block = 1:block.n
            color_i = colors(mod(i_block - 1, size(colors, 1)) + 1, :);
            legend_handles(i_block) = plot( ...
                time_out(excitation_idx), response_norm_out(excitation_idx, i_block), ...
                '-', 'Color', color_i, 'LineWidth', response_line_width);
            plot( ...
                time_out(free_vibration_idx), response_norm_out(free_vibration_idx, i_block), ...
                '--', 'Color', color_i, 'LineWidth', response_line_width, ...
                'HandleVisibility', 'off');
        end

        xline(t_excitation_end, '--', 'Color', [0.55, 0.55, 0.55], ...
            'LineWidth', 0.8, 'HandleVisibility', 'off');
        add_stage_labels(ax, time_out, response_norm_out, t_excitation_end);
        legend(legend_handles, compose('Block %d', 1:block.n), 'Location', 'best');
        return;
    end

    legend(compose('Block %d', 1:block.n), 'Location', 'best');
end

function add_stage_labels(ax, time_out, response_norm_out, t_excitation_end)
    finite_response = response_norm_out(isfinite(response_norm_out));
    if isempty(finite_response)
        return;
    end

    y_min = min(finite_response);
    y_max = max(finite_response);
    y_padding = max(0.08 * (y_max - y_min), 0.05);
    ylim(ax, [y_min - y_padding, y_max + y_padding]);
    y_text = y_max + 0.45 * y_padding;

    x_start = time_out(1);
    x_end = time_out(end);
    text(ax, 0.5 * (x_start + t_excitation_end), y_text, 'Excitation', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'Color', [0.30, 0.30, 0.30], 'FontWeight', 'bold');
    text(ax, 0.5 * (t_excitation_end + x_end), y_text, 'Free vibration', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'Color', [0.30, 0.30, 0.30], 'FontWeight', 'bold');
end

function value = get_option_value(options, field_name, default_value)
    if isstruct(options) && isfield(options, field_name) && ~isempty(options.(field_name))
        value = options.(field_name);
    else
        value = default_value;
    end
end

function comparison = compute_response_comparison(result_a, result_b)
    max_a = max(abs(result_a.normed), [], 'all');
    max_b = max(abs(result_b.normed), [], 'all');
    max_abs_difference = abs(max_a - max_b);

    final_a = result_a.normed(end, :);
    final_b = result_b.normed(end, :);
    valid_final = all(isfinite(final_a)) && all(isfinite(final_b));
    if valid_final
        final_difference = max(abs(final_a - final_b));
    else
        final_difference = NaN;
    end

    comparison = struct( ...
        'max_a', max_a, ...
        'max_b', max_b, ...
        'max_abs_difference', max_abs_difference, ...
        'final_difference', final_difference, ...
        'event_count_a', numel(result_a.events.times), ...
        'event_count_b', numel(result_b.events.times));
end

function print_final_report(main_result, diagnostic_labels, diagnostic_comparisons)
    fprintf('\nExample completed.\n');
    fprintf('\nDefault simulation result: analytic Jacobian, Coriolis/centrifugal disabled\n');
    fprintf('    output samples: %d\n', numel(main_result.time));
    fprintf('    final time: %.4f s\n', main_result.time(end));
    fprintf('    max |theta/theta_c|: %.4f\n', max(abs(main_result.normed), [], 'all'));
    print_event_summary(main_result.events);

    for k = 1:numel(diagnostic_labels)
        print_comparison_summary(diagnostic_labels{k}, diagnostic_comparisons{k});
    end

    fprintf('\nRecommended efficient setting for larger runs: ');
    fprintf('jacobian_method = ''analytic'', use_coriolis_term = false.\n');
end

function print_event_summary(events)
    if isempty(events.times)
        fprintf('    motion-limit events: none\n');
    else
        fprintf('    motion-limit events: %d\n', numel(events.times));
        fprintf('    first event time: %.4f s\n', events.times(1));
    end
end

function print_comparison_summary(label, comparison)
    fprintf('\n%s\n', label);
    fprintf('    max |theta/theta_c|: %.6g vs %.6g\n', ...
        comparison.max_a, comparison.max_b);
    fprintf('    absolute max-response difference: %.6g\n', ...
        comparison.max_abs_difference);
    fprintf('    final-state max difference: %.6g\n', ...
        comparison.final_difference);
    fprintf('    motion-limit events: %d vs %d\n', ...
        comparison.event_count_a, comparison.event_count_b);
end
