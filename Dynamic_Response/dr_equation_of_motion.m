function dYdt = dr_equation_of_motion(t, Y, block, ground_motion)
%DR_EQUATION_OF_MOTION Evaluate the ODE right-hand side.
%
%   dYdt = dr_equation_of_motion(t, Y, block, ground_motion) assembles the
%   Lagrange equations for the multi-block rocking system and returns
%   [q_dot; q_ddot].

    n = block.n;
    q = Y(1:n);
    q_dot = Y(n+1:end);

    [interp_accel_h, interp_accel_v] = dr_interpolate_ground_motion(t, ground_motion);

    delta_jac = get_block_option(block, 'jacobian_delta', 1e-8);
    jacobian_method = get_block_option(block, 'jacobian_method', 'finite_difference');
    [J_x, J_y, block_updated] = dr_compute_centroid_jacobian(q, block, delta_jac, jacobian_method);
    J = [J_x; J_y];

    delta_L = block_updated.delta_L;
    delta_R = block_updated.delta_R;
    l_TL = block_updated.l_TL;
    l_TR = block_updated.l_TR;
    k_bar_new = block_updated.k_bar_new;

    M = J' * block.W_m * J + block.IG_d;

    use_coriolis_term = isfield(block, 'use_coriolis_term') && block.use_coriolis_term;
    if use_coriolis_term
        J_dot = compute_j_dot(q, q_dot, block, J, delta_jac, jacobian_method);
        C_cor_q_dot = J' * block.W_m * (J_dot * q_dot);
    else
        C_cor_q_dot = zeros(n, 1);
    end

    G = block.g * J_y' * block.m';
    Q_GM = -J_x' * block.m' * interp_accel_h - J_y' * block.m' * interp_accel_v;

    delta_current = [delta_L; delta_R];
    delta_current = delta_current(:);
    if isfield(block, 'delta_initial_bar') && ~isempty(block.delta_initial_bar)
        delta_initial_bar = block.delta_initial_bar;
    else
        delta_initial_bar = repelem(block.delta_initial, 2)';
    end
    delta_strain = delta_current - delta_initial_bar;
    F = k_bar_new .* delta_strain;

    L = zeros(n, 2*n);
    for i = 1:n
        L(i, 2*i - 1) = -l_TL(i);
        L(i, 2*i) = l_TR(i);
    end
    Q_F = L * F;

    C_damp_q_dot = (block.alpha * M + block.beta * block.K_damp) * q_dot;
    F_eff = Q_GM + Q_F - C_cor_q_dot - C_damp_q_dot - G;

    M_reg = M + eye(n) * 1e-9;
    q_ddot = M_reg \ F_eff;

    dYdt = [q_dot; q_ddot];
end

function J_dot = compute_j_dot(q, q_dot, block, J, delta_jac, jacobian_method)
    n = block.n;
    J_dot = zeros(2*n, n);
    for k = 1:n
        q_perturbed = q;
        q_perturbed(k) = q_perturbed(k) + delta_jac;
        [J_x_p, J_y_p] = dr_compute_centroid_jacobian(q_perturbed, block, delta_jac, jacobian_method);
        K_k = ([J_x_p; J_y_p] - J) / delta_jac;
        J_dot = J_dot + K_k * q_dot(k);
    end
end

function value = get_block_option(block, field_name, default_value)
    if isfield(block, field_name) && ~isempty(block.(field_name))
        value = block.(field_name);
    else
        value = default_value;
    end
end
