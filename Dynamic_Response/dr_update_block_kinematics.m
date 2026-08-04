function block = dr_update_block_kinematics(q_in, block)
%DR_UPDATE_BLOCK_KINEMATICS Update geometry and restoring spring quantities.
%
%   block = dr_update_block_kinematics(q, block) evaluates centroid,
%   contact-point, corner, spring-length, lever-arm, and nonlinear stiffness
%   quantities for the current generalized rotation vector q.

    n = block.n;
    theta = q_in(:)';

    c_x = zeros(n, 1);
    c_y = zeros(n, 1);
    c_x(1) = theta(1) * block.r(1);
    c_y(1) = block.r(1);

    if n > 1
        r_curr = block.r(2:n);
        r_prev = block.r(1:n-1);
        th_curr = theta(2:n);
        th_prev = theta(1:n-1);
        r_sum = r_curr + r_prev;
        weighted_angle = (r_curr .* th_curr + r_prev .* th_prev) ./ r_sum;

        c_x(2:n) = r_sum' .* sin(weighted_angle');
        c_y(2:n) = r_sum' .* cos(weighted_angle');
    end

    f_x = zeros(n, 1);
    f_y = zeros(n, 1);
    f_y(1) = block.r(1);

    if n > 1
        f_x(2:n) = r_curr' .* sin(weighted_angle');
        f_y(2:n) = r_curr' .* cos(weighted_angle');
    end

    if isfield(block, 'lower_sum_matrix') && ~isempty(block.lower_sum_matrix)
        T = block.lower_sum_matrix;
    else
        T = tril(ones(n));
    end

    X_G = T * c_x;
    Y_G = T * c_y;
    X_O = X_G - f_x;
    Y_O = Y_G - f_y;

    G_coords = [X_G, Y_G]';
    O_coords = [X_O, Y_O]';

    TL_coords = zeros(2, n);
    TR_coords = zeros(2, n);
    BL_coords = zeros(2, n);
    BR_coords = zeros(2, n);

    for i = 1:n
        b_i = block.b(i);
        h_i = block.h(i);

        BL_local = [-b_i; -h_i];
        BR_local = [ b_i; -h_i];
        TL_local = [-b_i;  h_i];
        TR_local = [ b_i;  h_i];

        th = -theta(i);
        R_matrix = [cos(th), -sin(th); sin(th), cos(th)];

        BL_coords(:, i) = R_matrix * BL_local + G_coords(:, i);
        BR_coords(:, i) = R_matrix * BR_local + G_coords(:, i);
        TL_coords(:, i) = R_matrix * TL_local + G_coords(:, i);
        TR_coords(:, i) = R_matrix * TR_local + G_coords(:, i);
    end

    FL_coords = block.FL_coords;
    FR_coords = block.FR_coords;

    delta_L = zeros(1, n);
    delta_R = zeros(1, n);
    l_TL = zeros(1, n);
    l_TR = zeros(1, n);

    for i = 1:n
        TL_i = TL_coords(:, i);
        TR_i = TR_coords(:, i);
        FL_i = FL_coords(:, i);
        FR_i = FR_coords(:, i);

        delta_L(i) = norm(TL_i - FL_i);
        delta_R(i) = norm(TR_i - FR_i);

        G_i = G_coords(:, i);

        v1_L = G_i - TL_i;
        v2_L = FL_i - TL_i;
        cross_prod_L = v1_L(1)*v2_L(2) - v1_L(2)*v2_L(1);
        l_TL(i) = abs(cross_prod_L) / norm(v2_L);

        v1_R = G_i - TR_i;
        v2_R = FR_i - TR_i;
        cross_prod_R = v1_R(1)*v2_R(2) - v1_R(2)*v2_R(1);
        l_TR(i) = abs(cross_prod_R) / norm(v2_R);
    end

    delta_L_strain = delta_L - block.delta_initial;
    delta_R_strain = delta_R - block.delta_initial;

    k_bar_base = repelem(block.k_base, 2)';
    k_bar_new = k_bar_base;

    block.G_coords = G_coords;
    block.O_coords = O_coords;
    block.TL_coords = TL_coords;
    block.TR_coords = TR_coords;
    block.BL_coords = BL_coords;
    block.BR_coords = BR_coords;
    block.delta_L = delta_L;
    block.delta_R = delta_R;
    block.delta_L_strain = delta_L_strain;
    block.delta_R_strain = delta_R_strain;
    block.l_TL = l_TL;
    block.l_TR = l_TR;
    block.k_bar_new = k_bar_new;
end
