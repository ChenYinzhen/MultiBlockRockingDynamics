function [J_x, J_y, block_at_q] = dr_compute_centroid_jacobian(q_in, block, delta, jacobian_method)
%DR_COMPUTE_CENTROID_JACOBIAN Compute centroid Jacobians for all blocks.
%
%   [J_x, J_y, block_at_q] = dr_compute_centroid_jacobian(q, block, delta,
%   method) returns dX_G/dq and dY_G/dq. method can be
%   'finite_difference' or 'analytic'. The analytic method is the default
%   high-performance path once enabled through sim_options or block fields.

    if nargin < 3 || isempty(delta)
        delta = 1e-8;
    end
    if nargin < 4 || isempty(jacobian_method)
        jacobian_method = get_block_option(block, 'jacobian_method', 'finite_difference');
    end

    block_at_q = dr_update_block_kinematics(q_in, block);

    switch lower(char(jacobian_method))
        case 'finite_difference'
            [J_x, J_y] = finite_difference_centroid_jacobian(q_in, block, delta);
        case 'analytic'
            [J_x, J_y] = analytic_centroid_jacobian(q_in, block);
        otherwise
            error('Unknown jacobian_method: %s. Use finite_difference or analytic.', jacobian_method);
    end
end

function [J_x, J_y] = finite_difference_centroid_jacobian(q_in, block, delta)
    n = block.n;
    J_x = zeros(n, n);
    J_y = zeros(n, n);

    for k = 1:n
        q_perturbed_p = q_in;
        q_perturbed_p(k) = q_perturbed_p(k) + delta;

        q_perturbed_n = q_in;
        q_perturbed_n(k) = q_perturbed_n(k) - delta;

        block_perturbed_p = dr_update_block_kinematics(q_perturbed_p, block);
        block_perturbed_n = dr_update_block_kinematics(q_perturbed_n, block);

        J_x(:, k) = (block_perturbed_p.G_coords(1, :) - block_perturbed_n.G_coords(1, :))' / (2 * delta);
        J_y(:, k) = (block_perturbed_p.G_coords(2, :) - block_perturbed_n.G_coords(2, :))' / (2 * delta);
    end
end

function [J_x, J_y] = analytic_centroid_jacobian(q_in, block)
    n = block.n;
    theta = q_in(:)';

    d_cx_dq = zeros(n, n);
    d_cy_dq = zeros(n, n);

    d_cx_dq(1, 1) = block.r(1);

    for i = 2:n
        r_prev = block.r(i - 1);
        r_curr = block.r(i);
        r_sum = r_prev + r_curr;
        weighted_angle = (r_curr * theta(i) + r_prev * theta(i - 1)) / r_sum;

        d_cx_dq(i, i - 1) = r_prev * cos(weighted_angle);
        d_cx_dq(i, i) = r_curr * cos(weighted_angle);
        d_cy_dq(i, i - 1) = -r_prev * sin(weighted_angle);
        d_cy_dq(i, i) = -r_curr * sin(weighted_angle);
    end

    T = get_block_option(block, 'lower_sum_matrix', tril(ones(n)));
    J_x = T * d_cx_dq;
    J_y = T * d_cy_dq;
end

function value = get_block_option(block, field_name, default_value)
    if isfield(block, field_name) && ~isempty(block.(field_name))
        value = block.(field_name);
    else
        value = default_value;
    end
end
