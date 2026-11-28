function [out, metrics] = E11_real_contour(cfg, R)
%E11_REAL_CONTOUR  Porcine model-error terms under other nominal contours and patterns (review M7, C1).
%   E7 built the porcine ensemble on the contour of a 23-kg pig (pig_23kg),
%   also for the neonatal piglets of the Dargaville data, and kept the
%   ventilation pattern fixed. E11 repeats the E7 ensemble (same prior on
%   shape distortion m and belt rotation, same reconstructor and electrode
%   numbering as the real data) with
%     - data-generating contours cfg.e11.contours (shape_library names,
%       e.g. pig_23kg, neonate, adult_male); the reconstruction mesh stays
%       pig_23kg as in the paper, so a different contour adds a shape
%       mismatch on top of the prior;
%     - a shift of the centre of the shape prior, cfg.e11.m_offset;
%     - the pattern fixed (as E7) or random (idx_draw_pattern, cfg.e10.pattern).
%   For each variant: b_mod and s_err of GI (blurred target), CoV and RL,
%   and, from the saved E7 real intervals (cfg.e11.e7_dir), the share of
%   PEEP plateaus whose noise interval excludes the bias-corrected value
%   (|b_mod| > z*s_n) and the median shift half-width, per recording.
%   No new reconstruction of the recordings is needed.
%   Outputs: E11_contour.csv, E11_real_excl.csv, E11_results.mat.
%
%   Author: Hoang Nhut Huynh

E = cfg.e11; P1 = cfg.e1; reg = data_registry();
z = idx_z(cfg.uq.level);
ent = reg.(E.dataset);
[ops, cfgd] = idx_real_setup(ent, cfg, E.method);
RS  = idx_resolution_maps(ops);
psf = mean(RS.res_elem, 'omitnan') / sqrt(2 * log(2));
qn = {'GI', 'CoV', 'RL'}; nq = numel(qn);

rsG = RandStream('mt19937ar', 'Seed', E.ens_seed);
em = P1.ens_m_range(1)   + diff(P1.ens_m_range)   * rand(rsG, E.n_ens, 1);
et = P1.ens_rot_range(1) + diff(P1.ens_rot_range) * rand(rsG, E.n_ens, 1);
pmodes = E.patterns;

Ti = readtable(fullfile(E.e7_dir, 'E7_real_intervals.csv'), 'TextType', 'string');
Ti = Ti(Ti.dataset == string(E.dataset), :);
Ti.rec = extractBefore(Ti.unit, '_seg');

crow = {}; xrow = {}; keep = {};
for c = 1:numel(E.contours)
    name = sprintf('%s_%del_lungs', E.contours{c}, ent.n_elec);
    try
        idx_make_fmdl(name, ent, 0);
    catch ME
        warning('IdxUQ:contour', 'E11: contour %s skipped (%s)', name, ME.message); continue
    end
    for o = 1:numel(E.m_offset)
        for pmi = 1:numel(pmodes)
            rsP = RandStream('mt19937ar', 'Seed', E.pat_seed);   % same pattern draws per variant
            Err = nan(E.n_ens, nq);
            for e = 1:E.n_ens
                fF = idx_order_electrodes(idx_make_fmdl(name, ent, E.m_offset(o) + em(e)), ent);
                if strcmp(pmodes{pmi}, 'random'), cP = idx_draw_pattern(cfgd, rsP, cfg.e10.pattern);
                else, cP = cfgd; end
                st = sim_states(fF, cP, et(e));
                g  = idx_from_states(st, ops, cP);
                gb = sim_truth_blur(st.truth, psf, cP);
                Err(e, :) = [g.GI - gb.GI, g.CoV - st.truth.g.CoV, g.RL - st.truth.g.RL];
            end
            b = mean(Err, 1, 'omitnan'); s = std(Err, 0, 1, 'omitnan');
            fprintf('E11 %-10s m0=%+.2f %-6s: b_mod GI %.3f CoV %.2f RL %.3f | s_err CoV %.2f\n', ...
                E.contours{c}, E.m_offset(o), pmodes{pmi}, b(1), b(2), b(3), s(2));
            keep{end+1} = struct('contour', E.contours{c}, 'm_offset', E.m_offset(o), ...
                'pattern', pmodes{pmi}, 'Err', Err); %#ok<AGROW>
            for i = 1:nq
                crow{end+1} = struct('contour', E.contours{c}, 'm_offset', E.m_offset(o), ...
                    'pattern', pmodes{pmi}, 'index', qn{i}, 'b_mod', b(i), 's_err', s(i), ...
                    'n_ens', nnz(~isnan(Err(:, i)))); %#ok<AGROW>
                Tq = Ti(Ti.index == string(qn{i}), :);
                recs = [unique(Tq.rec); "all"];
                for r = 1:numel(recs)
                    if recs(r) == "all", m = true(height(Tq), 1); else, m = Tq.rec == recs(r); end
                    sn = Tq.sd_noise(m);
                    xrow{end+1} = struct('contour', E.contours{c}, 'm_offset', E.m_offset(o), ...
                        'pattern', pmodes{pmi}, 'index', qn{i}, 'recording', char(recs(r)), ...
                        'n_plateaus', nnz(m), 'excl_share', mean(abs(b(i)) > z * sn), ...
                        'median_hw_shift', median(z * sqrt(sn.^2 + s(i)^2))); %#ok<AGROW>
                end
            end
        end
    end
end
Tc = struct2table([crow{:}]); Tx = struct2table([xrow{:}]);
writetable(Tc, fullfile(R.dir, 'E11_contour.csv'));
writetable(Tx, fullfile(R.dir, 'E11_real_excl.csv'));
disp(Tc);
out = struct('em', em, 'et', et, 'psf', psf, 'variants', {keep});
save(fullfile(R.dir, 'E11_results.mat'), '-struct', 'out');

sel = strcmp(Tc.index, 'CoV');
metrics.primary_name  = 'range_b_mod_CoV';
metrics.primary_value = max(Tc.b_mod(sel)) - min(Tc.b_mod(sel));
selx = strcmp(Tx.index, 'CoV') & strcmp(Tx.recording, 'all');
metrics.excl_CoV_min = min(Tx.excl_share(selx));
metrics.excl_CoV_max = max(Tx.excl_share(selx));
end
