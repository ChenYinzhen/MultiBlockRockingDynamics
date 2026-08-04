function [value, isterminal, direction] = dr_event_check(~, Y, block, ~)
%DR_EVENT_CHECK Stop integration at motion-limit events.
%
%   [value, isterminal, direction] = dr_event_check(t, Y, block,
%   ground_motion) defines overturning and near-zero lever-arm events for
%   the ODE solver. All detected events terminate the current integration.

    n = block.n;
    q = Y(1:n);

    lever_arm_threshold = 0.1;

    value_overturn = abs(q) - block.theta_c';

    if n > 1
        block_current = dr_update_block_kinematics(q, block);
        value_l_TL = block_current.l_TL' - lever_arm_threshold;
        value_l_TR = block_current.l_TR' - lever_arm_threshold;
    else
        value_l_TL = [];
        value_l_TR = [];
    end

    value = [value_overturn; value_l_TL; value_l_TR];
    isterminal = ones(size(value));

    direction_overturn = ones(n, 1);
    direction_l_TL = -ones(numel(value_l_TL), 1);
    direction_l_TR = -ones(numel(value_l_TR), 1);
    direction = [direction_overturn; direction_l_TL; direction_l_TR];
end
