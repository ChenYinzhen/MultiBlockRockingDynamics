function [time_out, response_raw_out, response_norm_out, events_summary] = dr_simulate_rocking_response(block, ground_motion, sim_options)
%DR_SIMULATE_ROCKING_RESPONSE Integrate the multi-block rocking response.
%
%   [time, raw, normed, events] = dr_simulate_rocking_response(block,
%   ground_motion, sim_options) runs an ODE simulation for one input record.
%   sim_options may define q0, q_dot0, initial_state, duration_multiple,
%   energy_threshold_ratio, max_step, rel_tol, abs_tol, ode_solver,
%   use_coriolis_term, jacobian_method, and run_label.

    if nargin < 3 || isempty(sim_options)
        sim_options = struct();
    end

    n = block.n;
    block.use_coriolis_term = get_option_value( ...
        sim_options, ...
        'use_coriolis_term', ...
        get_option_value(block, 'use_coriolis_term', false));
    block.jacobian_method = get_option_value( ...
        sim_options, ...
        'jacobian_method', ...
        get_option_value(block, 'jacobian_method', 'finite_difference'));

    energy_threshold_ratio = get_option_value(sim_options, 'energy_threshold_ratio', 1e-3);
    duration_multiple = get_option_value(sim_options, 'duration_multiple', 1);
    t_excitation_end = ground_motion.time_series(end);
    free_vibration_duration = duration_multiple * t_excitation_end;
    t_total_end = t_excitation_end + free_vibration_duration;

    Y0 = build_initial_state(block, sim_options);
    q0 = Y0(1:n);
    q_dot0 = Y0(n+1:end);

    segment_times = cell(4, 1);
    segment_states = cell(4, 1);
    segment_count = 1;
    segment_times{segment_count} = 0;
    segment_states{segment_count} = Y0';

    events_summary = struct('times', [], 'states', [], 'indices', []);
    current_time = 0;
    E_benchmark = -1;
    if free_vibration_duration > 0
        max_energy_global = max(abs(dr_compute_energy(q0, q_dot0, block)), 1e-10);
    else
        max_energy_global = 0;
    end

    termination_mode = 0;

    ode_solver = select_ode_solver(get_option_value(sim_options, 'ode_solver', 'ode45'));
    rel_tol = get_option_value(sim_options, 'rel_tol', 1e-6);
    abs_tol = get_option_value(sim_options, 'abs_tol', 1e-8);
    max_step = get_option_value(sim_options, 'max_step', 1e-2);
    run_label = get_option_value(sim_options, 'run_label', 'dynamic response');
    ode_options = odeset( ...
        'Events', @(t, Y) dr_event_check(t, Y, block, ground_motion), ...
        'Refine', 4, ...
        'RelTol', rel_tol, ...
        'AbsTol', abs_tol * ones(1, 2*n), ...
        'MaxStep', max_step);

    if free_vibration_duration > 0
        fprintf(['    -> Starting simulation [%s]: total duration %.2f s ', ...
            '(excitation %.2f s + free vibration %.2f s), max_step = %.6g s\n'], ...
            run_label, t_total_end, t_excitation_end, free_vibration_duration, max_step);
    else
        fprintf(['    -> Starting simulation [%s]: total duration %.2f s, ', ...
            'max_step = %.6g s\n'], run_label, t_total_end, max_step);
    end

    while current_time < t_total_end * 0.999
        if current_time < t_excitation_end
            t_next_stop = t_excitation_end;
        else
            if E_benchmark == -1
                E_benchmark = max(abs(dr_compute_energy(Y0(1:n), Y0(n+1:end), block)), 1e-10);
                max_energy_global = max(max_energy_global, E_benchmark);
                fprintf('    -> Excitation ended at t = %.2f s. Energy benchmark = %.4e\n', ...
                    current_time, E_benchmark);
            end

            current_energy = abs(dr_compute_energy(Y0(1:n), Y0(n+1:end), block));
            max_energy_global = max(max_energy_global, current_energy);

            if current_energy < energy_threshold_ratio * max_energy_global
                fprintf('    -> Simulation stopped at t = %.4f s: free-vibration energy fell below threshold.\n', current_time);
                termination_mode = 2;
                break;
            end

            t_next_stop = t_total_end;
        end

        t_span_segment = [current_time, t_next_stop];
        if t_span_segment(1) >= t_span_segment(2)
            current_time = current_time + 1e-5;
            continue;
        end

        [t_seg, Y_seg, te, ye, ie] = ode_solver( ...
            @(t, Y) dr_equation_of_motion(t, Y, block, ground_motion), ...
            t_span_segment, Y0, ode_options);

        if numel(t_seg) > 1
            segment_count = segment_count + 1;
            if segment_count > numel(segment_times)
                segment_times{segment_count + 4} = [];
                segment_states{segment_count + 4} = [];
            end
            segment_times{segment_count} = t_seg(2:end);
            segment_states{segment_count} = Y_seg(2:end, :);
        end

        current_time = t_seg(end);
        Y0 = Y_seg(end, :)';

        if ~isempty(te)
            fprintf('    -> Terminated at t = %.4f s: motion-limit event detected (ID: %d).\n', te(1), ie(1));
            events_summary.times = [events_summary.times; te(1)];
            events_summary.states = [events_summary.states; ye(1, :)];
            events_summary.indices = [events_summary.indices; ie(1)];
            termination_mode = 1;
            break;
        end
    end

    time_out = vertcat(segment_times{1:segment_count});
    response_raw_out = vertcat(segment_states{1:segment_count});

    fprintf('    -> Simulation loop finished [%s] at t = %.4f s.\n', ...
        run_label, time_out(end));

    if time_out(end) < t_total_end
        if termination_mode == 1
            response_pad = NaN(1, 2*n);
        else
            response_pad = zeros(1, 2*n);
        end
        time_out = [time_out; t_total_end];
        response_raw_out = [response_raw_out; response_pad];
    end

    theta_out = response_raw_out(:, 1:n);
    theta_c_bar = repmat(block.theta_c, size(theta_out, 1), 1);
    response_norm_out = theta_out ./ theta_c_bar;
end

function Y0 = build_initial_state(block, sim_options)
    n = block.n;
    if isfield(sim_options, 'initial_state') && ~isempty(sim_options.initial_state)
        Y0 = sim_options.initial_state(:);
        if numel(Y0) ~= 2*n
            error('sim_options.initial_state length must be 2*n. Current length is %d; expected %d.', numel(Y0), 2*n);
        end
    else
        q0 = get_option_value(sim_options, 'q0', block.q_initial);
        q_dot0 = get_option_value(sim_options, 'q_dot0', zeros(n, 1));
        Y0 = [q0(:); q_dot0(:)];
        if numel(Y0) ~= 2*n
            error('sim_options.q0 and sim_options.q_dot0 must both have length n.');
        end
    end
end

function ode_solver = select_ode_solver(ode_solver_name)
    switch lower(ode_solver_name)
        case 'ode45'
            ode_solver = @ode45;
        case 'ode15s'
            ode_solver = @ode15s;
        otherwise
            error('Unknown ODE solver: %s. Supported solvers are ode45 and ode15s.', ode_solver_name);
    end
end

function value = get_option_value(options, field_name, default_value)
    if isstruct(options) && isfield(options, field_name) && ~isempty(options.(field_name))
        value = options.(field_name);
    else
        value = default_value;
    end
end
