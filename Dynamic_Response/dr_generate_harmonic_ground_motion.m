function ground_motion = dr_generate_harmonic_ground_motion(harmonic_inputs)
%DR_GENERATE_HARMONIC_GROUND_MOTION Build a discrete harmonic input record.
%
%   ground_motion = dr_generate_harmonic_ground_motion(harmonic_inputs)
%   returns a structure compatible with dr_interpolate_ground_motion.
%   Required fields are amplitude_ratio, omega, dt, and n_cycles. Optional
%   fields include phase, vertical_ratio, and vertical_phase.

    g = 9.81;

    required_fields = {'amplitude_ratio', 'omega', 'dt', 'n_cycles'};
    for i = 1:numel(required_fields)
        field_name = required_fields{i};
        if ~isfield(harmonic_inputs, field_name) || isempty(harmonic_inputs.(field_name))
            error('harmonic_inputs is missing required field: %s.', field_name);
        end
    end

    amplitude_ratio = harmonic_inputs.amplitude_ratio;
    omega = harmonic_inputs.omega;
    dt = harmonic_inputs.dt;
    n_cycles = harmonic_inputs.n_cycles;
    phase = get_optional_field(harmonic_inputs, 'phase', 0);
    vertical_ratio = get_optional_field(harmonic_inputs, 'vertical_ratio', 0);
    vertical_phase = get_optional_field(harmonic_inputs, 'vertical_phase', phase);

    if omega <= 0
        error('harmonic_inputs.omega must be positive.');
    end
    if dt <= 0
        error('harmonic_inputs.dt must be positive.');
    end
    if n_cycles <= 0
        error('harmonic_inputs.n_cycles must be positive.');
    end

    forcing_period = 2*pi/omega;
    total_duration = n_cycles * forcing_period;

    time_series = (0:dt:total_duration)';
    if time_series(end) < total_duration
        time_series = [time_series; total_duration];
    end

    ugx = amplitude_ratio * g * sin(omega * time_series + phase);
    ugz = vertical_ratio * g * sin(omega * time_series + vertical_phase);

    ground_motion = struct();
    ground_motion.type = 'harmonic';
    ground_motion.evaluation_mode = 'analytic';
    ground_motion.file_name_H = 'generated_harmonic_horizontal';
    ground_motion.file_name_V = 'generated_harmonic_vertical';
    ground_motion.dt = dt;
    ground_motion.scale_factor = 1.0;
    ground_motion.amplitude_ratio = amplitude_ratio;
    ground_motion.amplitude_mps2 = amplitude_ratio * g;
    ground_motion.vertical_ratio = vertical_ratio;
    ground_motion.vertical_mps2 = vertical_ratio * g;
    ground_motion.omega = omega;
    ground_motion.frequency_hz = omega / (2*pi);
    ground_motion.forcing_period = forcing_period;
    ground_motion.n_cycles = n_cycles;
    ground_motion.phase = phase;
    ground_motion.vertical_phase = vertical_phase;
    ground_motion.time_series = time_series;
    ground_motion.ugx = ugx;
    ground_motion.ugz = ugz;
    ground_motion.num_points = numel(time_series);
end

function value = get_optional_field(input_struct, field_name, default_value)
    if isfield(input_struct, field_name) && ~isempty(input_struct.(field_name))
        value = input_struct.(field_name);
    else
        value = default_value;
    end
end
