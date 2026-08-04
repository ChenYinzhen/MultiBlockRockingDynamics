function [ah, av] = dr_interpolate_ground_motion(t, ground_motion)
%DR_INTERPOLATE_GROUND_MOTION Interpolate horizontal and vertical accelerations.
%
%   [ah, av] = dr_interpolate_ground_motion(t, ground_motion) returns the
%   acceleration components at ODE time t. Values outside the input record
%   are treated as zero, so the system enters free vibration after the
%   forcing record ends.

    time_series = ground_motion.time_series(:);

    if t < time_series(1) || t > time_series(end)
        ah = 0;
        av = 0;
        return;
    end

    evaluation_mode = get_optional_field(ground_motion, 'evaluation_mode', 'sampled');
    if strcmpi(get_optional_field(ground_motion, 'type', ''), 'harmonic') && ...
            strcmpi(evaluation_mode, 'analytic')
        amplitude_mps2 = get_optional_field(ground_motion, 'amplitude_mps2', 0);
        vertical_mps2 = get_optional_field(ground_motion, 'vertical_mps2', 0);
        omega = get_optional_field(ground_motion, 'omega', NaN);
        phase = get_optional_field(ground_motion, 'phase', 0);
        vertical_phase = get_optional_field(ground_motion, 'vertical_phase', phase);
        if ~isfinite(omega)
            error('Analytic harmonic ground motion requires a finite omega value.');
        end
        ah = amplitude_mps2 * sin(omega * t + phase);
        av = vertical_mps2 * sin(omega * t + vertical_phase);
        return;
    end

    ah = interp1(time_series, ground_motion.ugx(:), t, 'linear');
    av = interp1(time_series, ground_motion.ugz(:), t, 'linear');
end

function value = get_optional_field(input_struct, field_name, default_value)
% Read an optional ground-motion field with a fallback value.
    if isstruct(input_struct) && isfield(input_struct, field_name) && ~isempty(input_struct.(field_name))
        value = input_struct.(field_name);
    else
        value = default_value;
    end
end
