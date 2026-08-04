function block = dr_build_block_static(block_inputs)
%DR_BUILD_BLOCK_STATIC Build time-independent multi-block parameters.
%
%   block = dr_build_block_static(block_inputs) validates the block geometry
%   and computes static mass, inertia, spring, damping, anchor, and initial
%   state quantities used by the dynamic solver.

    block = block_inputs;
    block.n = numel(block.rho);

    if block.n == 0
        warning('dr_build_block_static:EmptyInput', 'The block input contains zero blocks.');
        return;
    end

    block.lower_sum_matrix = tril(ones(block.n));

    if block.n > 1
        for i = 2:block.n
            if block.B(i) > block.B(i-1)
                error(['Invalid block geometry: width of block %d (%.4g) ', ...
                    'cannot exceed width of block %d below it (%.4g).'], ...
                    i, block.B(i), i-1, block.B(i-1));
            end
        end
    end

    block.b = block.B / 2;
    block.h = block.H / 2;

    block.m = zeros(1, block.n);
    block.r = zeros(1, block.n);
    block.theta_c = zeros(1, block.n);
    block.IG = zeros(1, block.n);
    block.IO = zeros(1, block.n);

    for i = 1:block.n
        b = block.b(i);
        h = block.h(i);

        r = sqrt(b^2 + h^2);
        theta_c = atan(b / h);

        area = 2 * (r^2 * theta_c + b*h);
        m = block.rho(i) * area;

        numerator_IG = m * (3*r^4*theta_c + 3*b^3*h + b*h^3);
        denominator_IG = 6*r^2*theta_c + 6*b*h;
        IG = numerator_IG / denominator_IG;

        numerator_IO = m * (9*r^4*theta_c + 9*b^3*h + 7*b*h^3);
        denominator_IO = 6*r^2*theta_c + 6*b*h;
        IO = numerator_IO / denominator_IO;

        block.r(i) = r;
        block.theta_c(i) = theta_c;
        block.m(i) = m;
        block.IG(i) = IG;
        block.IO(i) = IO;
    end

    if ~isfield(block, 'k0')
        error('Missing spring stiffness scale k0 in block_inputs.');
    end

    block.k_base = block.k0 * block.m;

    fix_point_multiple = block.FP;
    fix_point_x_distant = fix_point_multiple * block.b(1);

    block.delta_initial = fix_point_x_distant - block.b;
    block.delta_initial_bar = repelem(block.delta_initial, 2)';

    block.FL_coords = zeros(2, block.n);
    block.FR_coords = zeros(2, block.n);
    block.FL_coords(1, :) = -fix_point_x_distant;
    block.FR_coords(1, :) =  fix_point_x_distant;

    if block.n == 1
        base_stack_heights = 0;
    else
        base_stack_heights = [0, cumsum(2 * block.r(1:block.n-1))];
    end

    y_anchors = base_stack_heights + block.r + block.h;
    block.FL_coords(2, :) = y_anchors;
    block.FR_coords(2, :) = y_anchors;

    block.m_d = diag(block.m);
    block.IG_d = diag(block.IG);
    block.W_m = blkdiag(block.m_d, block.m_d);

    p_init = get_block_field(block, 'init_start_position', block.n + 1);
    a = get_block_field(block, 'init_theta', 0);

    q_initial = zeros(block.n, 1);
    if p_init <= block.n
        q_initial(p_init:block.n) = a;
    end
    block.q_initial = q_initial;

    block.Y_G_initial = compute_initial_centroid_heights(block, p_init, a);
    block.V_initial = block.g * block.m * block.Y_G_initial;

    block.subsys_m_total = sum(block.m(1:block.n));
    moment_of_mass_total = 0;
    for k = 1:block.n
        base_height_k = sum(2 * block.r(1:k-1));
        h_k_relative = base_height_k + block.r(k);
        moment_of_mass_total = moment_of_mass_total + block.m(k) * h_k_relative;
    end
    block.subsys_h_total = moment_of_mass_total / block.subsys_m_total;

    total_inertia = 0;
    for k = 1:block.n
        base_height_k = sum(2 * block.r(1:k-1));
        h_k_relative = base_height_k + block.r(k);
        d_k_sq = h_k_relative^2;
        total_inertia = total_inertia + block.IG(k) + block.m(k) * d_k_sq;
    end
    block.subsys_IO_total = total_inertia;

    block.subsys_m_top = block.m(block.n);
    block.subsys_h_top = block.r(block.n);
    block.subsys_IO_top = block.IO(block.n);

    I_sys = block.subsys_IO_total;
    M_sys_g_h_sys = block.subsys_m_total * block.g * block.subsys_h_total;
    K_F_all = 2 * block.k_base .* ((block.h + block.r) .^ 2);
    K_F_total = sum(K_F_all);
    K_1 = K_F_total - M_sys_g_h_sys;

    if K_1 <= 0
        error('The q = 0 state is unstable: spring stiffness is too small for the whole system.');
    end

    omega_1 = sqrt(K_1 / I_sys);

    if block.n > 1
        I_top = block.subsys_IO_top;
        K_Gn = block.subsys_m_top * block.g * block.subsys_h_top;
        K_Fn = 2 * block.k_base(block.n) * (block.h(block.n) + block.r(block.n))^2;
        K_n = K_Fn - K_Gn;
        if K_n <= 0
            error('The q = 0 state is unstable: spring stiffness is too small for top block %d.', block.n);
        end
        omega_2 = sqrt(K_n / I_top);
    else
        omega_2 = 10 * omega_1;
    end

    block.omega_1 = omega_1;
    block.omega_2 = omega_2;

    ksi_1 = block.ksi(1);
    ksi_2 = block.ksi(2);
    A_matrix = 0.5 * [1/omega_1, omega_1; 1/omega_2, omega_2];
    coeffs = A_matrix \ [ksi_1; ksi_2];

    block.alpha = coeffs(1);
    block.beta = coeffs(2);
    block.K_damp = diag(K_F_all);
end

function Y_G_initial = compute_initial_centroid_heights(block, p_init, a)
    Y_G_initial = zeros(block.n, 1);
    Y_G_initial(1) = block.r(1);

    if block.n == 1
        return;
    end

    r_current = block.r(2:block.n);
    r_prev = block.r(1:block.n-1);
    base_terms = r_current + r_prev;
    cos_factors = ones(1, block.n - 1);

    if p_init <= block.n && a ~= 0
        if p_init == 1
            cos_factors(:) = cos(a);
        else
            cos_factors(p_init:block.n-1) = cos(a);
            cos_factors(p_init-1) = cos(a * block.r(p_init) / ...
                (block.r(p_init) + block.r(p_init-1)));
        end
    end

    terms_to_sum = base_terms .* cos_factors;
    Y_G_initial(2:block.n) = block.r(1) + cumsum(terms_to_sum)';
end

function value = get_block_field(block, field_name, default_value)
    if isfield(block, field_name) && ~isempty(block.(field_name))
        value = block.(field_name);
    else
        value = default_value;
    end
end
