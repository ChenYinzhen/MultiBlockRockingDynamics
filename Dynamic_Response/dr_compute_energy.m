function E = dr_compute_energy(q, q_dot, block)
%DR_COMPUTE_ENERGY Compute kinetic plus relative potential energy.
%
%   E = dr_compute_energy(q, q_dot, block) evaluates the mechanical energy
%   used by the free-vibration termination check.

    delta = 1e-7;
    if isfield(block, 'jacobian_method') && ~isempty(block.jacobian_method)
        jacobian_method = block.jacobian_method;
    else
        jacobian_method = 'finite_difference';
    end

    [J_x, J_y, block_current] = dr_compute_centroid_jacobian(q, block, delta, jacobian_method);
    J = [J_x; J_y];
    G_coords_current = block_current.G_coords;

    M = J' * block.W_m * J + block.IG_d;
    T = 0.5 * q_dot' * M * q_dot;

    Y_G_current = G_coords_current(2, :)';
    delta_Y_G = Y_G_current - block.Y_G_initial;
    V = block.g * block.m * delta_Y_G;

    E = T + V;
end
