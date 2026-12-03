function out = py_c3cn_probe_effective(factors, n_random, seed, co2_levels_ppm, rel_tol)
% Which parameters actually change the model equations?
%
% Every positive K entry and every positive Vmax entry is multiplied by each factor in turn,
% and the right-hand side of C3_CN_MB (dx/dt and A_net, via py_c3cn_rhs_anet) is evaluated at
% a set of probe states. A parameter is "effective" if any output changes at any probe state
% for any factor. This finds, directly from the model, the entries that C3_CN_MB
%   - reads but never uses in a rate law (e.g. KM8, KM101-KM103, KMf2_ADP),
%   - overwrites with a constant after reading (e.g. KE_DiT1_chl = 1, KM_GLU_sink = 300),
%   - shadows by a later assignment to the same variable name (K(111,1) by K(112,1)),
%   - does not read at all (none in the published model, but checked anyway).
% Two factors (default 0.5 and 2) also catch parameters inside min()/max() that are not
% binding in one direction (e.g. V16, V17 in min(V16, ATP_yield*J)).
%
% Probe states: the initial state (clipped below at 1e-6), the same state at each CO2 level in
% co2_levels_ppm, and n_random random log-normal rescalings of it (seeded, reproducible).
%
% Output: out.k_effective (logical, size of K), out.vmax_effective (logical, size of Vmax),
%         out.n_states, out.n_rhs_calls, out.seconds

    global C3CN_CTX
    if isempty(C3CN_CTX)
        error('py_c3cn_probe_effective:NoContext', 'Call py_c3cn_init first.');
    end
    if nargin < 1 || isempty(factors);        factors = [0.5 2.0];            end
    if nargin < 2 || isempty(n_random);       n_random = 4;                   end
    if nargin < 3 || isempty(seed);           seed = 0;                       end
    if nargin < 4 || isempty(co2_levels_ppm); co2_levels_ppm = [80 400 1400]; end
    if nargin < 5 || isempty(rel_tol);        rel_tol = 1e-9;                 end

    ctx = C3CN_CTX;
    factors = reshape(double(factors), 1, []);
    t_start = tic;
    n_calls = 0;

    % ---------- probe states ----------
    x0 = max(ctx.Sub0(:), 1e-6);
    states = x0;
    for c = reshape(double(co2_levels_ppm), 1, [])
        xs = x0;
        xs(ctx.CO2_STATE_INDEX) = (c / 400) * 0.012;
        states(:, end + 1) = xs; %#ok<AGROW>
    end
    old_rng = rng;
    rng(double(seed), 'twister');
    for j = 1:double(n_random)
        states(:, end + 1) = x0 .* exp(0.3 * randn(size(x0))); %#ok<AGROW>
    end
    rng(old_rng);

    % ---------- reference outputs; drop states where the model errors ----------
    F0 = {};
    keep = [];
    for s = 1:size(states, 2)
        [F, ok] = local_rhs(states(:, s), ctx.K, ctx.Vmax, ctx);
        n_calls = n_calls + 1;
        if ok
            F0{end + 1} = F; %#ok<AGROW>
            keep(end + 1) = s; %#ok<AGROW>
        end
    end
    if isempty(keep)
        error('py_c3cn_probe_effective:NoState', 'The model right-hand side failed at every probe state.');
    end
    states = states(:, keep);
    n_states = size(states, 2);

    % ---------- K entries ----------
    k_effective = false(size(ctx.K));
    k_idx = find(ctx.K > 0);
    for ii = 1:numel(k_idx)
        hit = false;
        for f = factors
            Kp = ctx.K;
            Kp(k_idx(ii)) = Kp(k_idx(ii)) * f;
            for s = 1:n_states
                [F, ok] = local_rhs(states(:, s), Kp, ctx.Vmax, ctx);
                n_calls = n_calls + 1;
                if ~ok || local_changed(F, F0{s}, rel_tol)
                    hit = true;
                    break;
                end
            end
            if hit
                break;
            end
        end
        k_effective(k_idx(ii)) = hit;
    end

    % ---------- Vmax entries ----------
    vmax_effective = false(size(ctx.Vmax));
    v_idx = find(ctx.Vmax > 0);
    for ii = 1:numel(v_idx)
        hit = false;
        for f = factors
            Vp = ctx.Vmax;
            Vp(v_idx(ii)) = Vp(v_idx(ii)) * f;
            for s = 1:n_states
                [F, ok] = local_rhs(states(:, s), ctx.K, Vp, ctx);
                n_calls = n_calls + 1;
                if ~ok || local_changed(F, F0{s}, rel_tol)
                    hit = true;
                    break;
                end
            end
            if hit
                break;
            end
        end
        vmax_effective(v_idx(ii)) = hit;
    end

    out = struct();
    out.k_effective = k_effective;
    out.vmax_effective = vmax_effective;
    out.n_states = n_states;
    out.n_rhs_calls = n_calls;
    out.seconds = toc(t_start);

    fprintf('py_c3cn_probe_effective: %d of %d positive K entries and %d of %d positive Vmax entries change the model (%d probe states, %d RHS calls, %.1f s)\n', ...
        sum(k_effective(:)), numel(k_idx), sum(vmax_effective(:)), numel(v_idx), n_states, n_calls, out.seconds);
end


function [F, ok] = local_rhs(x, K, Vmax, ctx)
    try
        F = py_c3cn_rhs_anet(0, x, ctx.Pathway, Vmax, K, ctx.K_coef_list);
        F = F(:);
        ok = true;
    catch
        F = [];
        ok = false;
    end
end


function tf = local_changed(F, F0, rel_tol)
    % Any output whose finiteness changes, or that changes by more than rel_tol relative to its
    % reference value (any change at all where the reference value is exactly 0).
    if numel(F) ~= numel(F0)
        tf = true;
        return;
    end
    if any(isfinite(F) ~= isfinite(F0))
        tf = true;
        return;
    end
    fin = isfinite(F) & isfinite(F0);
    d = abs(F(fin) - F0(fin));
    tf = any(d > rel_tol * abs(F0(fin)));
end
