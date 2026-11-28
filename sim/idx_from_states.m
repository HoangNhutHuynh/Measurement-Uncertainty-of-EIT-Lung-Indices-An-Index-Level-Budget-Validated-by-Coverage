function g = idx_from_states(st, ops, cfg)
%IDX_FROM_STATES  Indices from the three states of sim_states.
%
%   Author: Hoang Nhut Huynh

tv = ops.A * (st.v_ins - st.v_exp);
g  = idx_from_tv(tv, ops, cfg);
g.dEELI_rel = sum(ops.A * (st.v_expB - st.v_exp)) / g.TVglob;
end
