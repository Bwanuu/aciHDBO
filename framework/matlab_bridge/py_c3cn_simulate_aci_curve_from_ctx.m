function result = py_c3cn_simulate_aci_curve_from_ctx(ctx, k_vec, co2_range, opts)
% Simulate the full A/Ci curve inside MATLAB for one candidate parameter vector.
%
% Inputs:
%   ctx       - [] to use the context kept in MATLAB by py_c3cn_init / py_c3cn_set_selection
%               (what c3cn_problem.py does), or a ctx struct as before
%   k_vec     - generic trainable vector: [selected K entries; selected Vmax entries]
%   co2_range - vector of CO2 values in ppm
%   opts      - struct with solver / steady-state settings
%
% The steady-state procedure is unchanged. Added, both off by default so results are identical:
%   opts.max_wall_seconds - stop an evaluation that takes longer than this (Inf = off); it is
%                           then reported as failed (success = false, anet_curve = Inf)
%   opts.use_jpattern     - give ode15s the Jacobian sparsity pattern (py_c3cn_jpattern) so it
%                           needs fewer right-hand-side calls per Jacobian (false = off)
%
% Output:
%   result struct with fields:
%       success
%       anet_curve
%       steady_flags
%       t_reached
%       final_state
%       msg
%       fail_index
%
% This function avoids calling MATLAB from Python inside the ODE solver loop.

    global C3CN_CTX

    if nargin < 4 || isempty(opts)
        opts = struct();
    end

    opts = fill_default_opts(opts);

    ctx_from_global = isempty(ctx);
    if ctx_from_global
        if isempty(C3CN_CTX)
            error('py_c3cn_simulate_aci_curve_from_ctx:NoContext', 'Call py_c3cn_init first.');
        end
        ctx = C3CN_CTX;
    end
    t_eval = tic;

    result = struct();
    result.success = true;
    result.anet_curve = nan(numel(co2_range), 1);
    result.steady_flags = false(numel(co2_range), 1);
    result.t_reached = nan(numel(co2_range), 1);
    result.final_state = [];
    result.msg = '';
    result.fail_index = 0;

    try
        % --------------------------
        % Build candidate K and Vmax once
        % --------------------------
        K_cand = ctx.K;
        Vmax_cand = ctx.Vmax;

        train_lin_idx = ctx.train_lin_idx(:);
        train_vmax_idx = ctx.train_vmax_idx(:);
        n_train_k = double(ctx.n_train_k);
        n_train_vmax = double(ctx.n_train_vmax);
        n_expected = n_train_k + n_train_vmax;

        k_vec = k_vec(:);
        if numel(k_vec) ~= n_expected
            error('Candidate vector length (%d) does not match expected trainable entries (%d = %d K + %d Vmax).', ...
                numel(k_vec), n_expected, n_train_k, n_train_vmax);
        end

        if n_train_k > 0
            K_cand(train_lin_idx) = k_vec(1:n_train_k);
        end

        if n_train_vmax > 0
            Vmax_cand(train_vmax_idx) = k_vec(n_train_k+1:end);
        end

        % --------------------------
        % Solver options (built once; same settings as before)
        % --------------------------
        ode_opts = odeset( ...
            'RelTol', opts.rtol, ...
            'AbsTol', opts.atol, ...
            'MaxStep', opts.max_step);
        if opts.use_jpattern
            if ~isfield(ctx, 'JPattern') || isempty(ctx.JPattern)
                ctx.JPattern = py_c3cn_jpattern(ctx);
                if ctx_from_global
                    C3CN_CTX.JPattern = ctx.JPattern;   % cache for later evaluations
                end
            end
            ode_opts = odeset(ode_opts, 'JPattern', ctx.JPattern);
        end
        if isfinite(opts.max_wall_seconds)
            ode_opts = odeset(ode_opts, 'OutputFcn', ...
                @(t, y, flag) local_time_up(flag, t_eval, opts.max_wall_seconds));
        end

        % --------------------------
        % Initial state
        % --------------------------
        x_current = ctx.Sub0(:);
        EPS = 1e-12;

        % --------------------------
        % Loop over CO2 points
        % --------------------------
        for i = 1:numel(co2_range)
            co2_ppm = double(co2_range(i));
            co2_chl_mM = (co2_ppm / 400.0) * 0.012;

            % Set current CO2 in state
            x_current(ctx.CO2_STATE_INDEX) = co2_chl_mM;

            % Tiered settings: first CO2 point vs remaining
            if i == 1
                dt_check = opts.dt_check_first;
                required_passes = opts.required_passes_first;
                warmup = opts.warmup_first;
                chunk_i = opts.chunk_first;
                t_max = opts.tmax_first;
            else
                dt_check = opts.dt_check_other;
                required_passes = opts.required_passes_other;
                warmup = opts.warmup_other;
                chunk_i = opts.chunk_other;
                t_max = opts.tmax_other;
            end

            steady_counter = 0;
            anet_window = [];
            prev_x = [];
            prev_anet = [];
            prev_sample_time = [];
            next_sample = dt_check;

            t0 = 0.0;
            x = max(x_current, EPS);
            steady_reached = false;
            anet_mean_steady = NaN;

            while (t0 < t_max) && (~steady_reached)
                t1 = min(t0 + chunk_i, t_max);

                rhs = @(t, x_) local_rhs(t, x_, ctx, K_cand, Vmax_cand);

                [t_sol, x_sol] = ode15s(rhs, [t0 t1], x, ode_opts);

                if toc(t_eval) > opts.max_wall_seconds
                    error('py_c3cn:TimeLimit', 'Evaluation exceeded max_wall_seconds = %g s.', ...
                        opts.max_wall_seconds);
                end

                if isempty(t_sol) || isempty(x_sol)
                    x = max(x, EPS);
                    t0 = t1;
                    break;
                end

                x_end = max(x_sol(end, :).', EPS);

                if next_sample < warmup
                    next_sample = ceil(warmup / dt_check) * dt_check;
                end

                if next_sample <= t1 + 1e-12
                    t_samples = next_sample:dt_check:t1;

                    for ts = t_samples
                        x_ts = interp1(t_sol, x_sol, ts, 'pchip').';
                        x_ts = max(x_ts, EPS);

                        % Compute Anet at this sampled state
                        [~, anet_ts] = local_rhs_and_anet(ts, x_ts, ctx, K_cand, Vmax_cand);

                        if isempty(prev_x)
                            prev_x = x_ts;
                            prev_anet = anet_ts;
                            prev_sample_time = ts;
                        else
                            dA_dt = abs(anet_ts - prev_anet) / dt_check;
                            rel_dx = max(abs(x_ts - prev_x) / dt_check);

                            if (dA_dt < opts.dA_dt_thresh) && (rel_dx < opts.rel_dx_thresh)
                                steady_counter = steady_counter + 1;
                                anet_window(end+1, 1) = anet_ts; %#ok<AGROW>
                                if numel(anet_window) > required_passes
                                    anet_window = anet_window(end-required_passes+1:end);
                                end
                            else
                                steady_counter = 0;
                                anet_window = [];
                            end

                            prev_x = x_ts;
                            prev_anet = anet_ts;
                            prev_sample_time = ts; %#ok<NASGU>

                            if steady_counter >= required_passes
                                steady_reached = true;
                                if ~isempty(anet_window)
                                    anet_mean_steady = mean(anet_window);
                                else
                                    anet_mean_steady = anet_ts;
                                end
                                x = x_ts;
                                t0 = ts;
                                break;
                            end
                        end
                    end

                    if ~isempty(t_samples)
                        next_sample = t_samples(end) + dt_check;
                    end
                end

                if ~steady_reached
                    x = x_end;
                    t0 = t_sol(end);
                end
            end

            if steady_reached
                result.anet_curve(i) = anet_mean_steady;
                result.steady_flags(i) = true;
                result.t_reached(i) = t0;
                x_current = max(x, EPS);
            else
                [~, anet_fallback] = local_rhs_and_anet(t0, max(x, EPS), ctx, K_cand, Vmax_cand);
                result.anet_curve(i) = anet_fallback;
                result.steady_flags(i) = false;
                result.t_reached(i) = t0;
                x_current = max(x, EPS);
            end

            % Same screening rule as Python version for non-initial evaluations
            if (i == 1) && (~opts.is_initial)
                if (~isfinite(result.anet_curve(i))) || (result.anet_curve(i) < -30) || (result.anet_curve(i) > 1000)
                    result.success = false;
                    result.anet_curve = inf(size(result.anet_curve));
                    result.msg = 'Initial CO2 point produced invalid Anet.';
                    result.fail_index = i;
                    result.final_state = x_current;
                    return;
                end
            end
        end

        result.final_state = x_current;

    catch ME
        result.success = false;
        result.anet_curve = inf(numel(co2_range), 1);
        result.msg = ME.message;
        result.fail_index = -1;
        result.final_state = [];
    end
end


% ============================================================
% Local helpers
% ============================================================

function dxdt = local_rhs(t, x, ctx, K_cand, Vmax_cand)
    out = py_c3cn_rhs_anet(t, x, ctx.Pathway, Vmax_cand, K_cand, ctx.K_coef_list);
    dxdt = out(1:end-1);
end

function [dxdt, anet] = local_rhs_and_anet(t, x, ctx, K_cand, Vmax_cand)
    out = py_c3cn_rhs_anet(t, x, ctx.Pathway, Vmax_cand, K_cand, ctx.K_coef_list);
    dxdt = out(1:end-1);
    anet = out(end);
end

function opts = fill_default_opts(opts)
    if ~isfield(opts, 'dA_dt_thresh');           opts.dA_dt_thresh = 1e-3; end
    if ~isfield(opts, 'rel_dx_thresh');          opts.rel_dx_thresh = 5e-1; end

    if ~isfield(opts, 'dt_check_first');         opts.dt_check_first = 180.0; end
    if ~isfield(opts, 'required_passes_first');  opts.required_passes_first = 1; end
    if ~isfield(opts, 'warmup_first');           opts.warmup_first = 360.0; end
    if ~isfield(opts, 'chunk_first');            opts.chunk_first = 600.0; end
    if ~isfield(opts, 'tmax_first');             opts.tmax_first = 1200.0; end

    if ~isfield(opts, 'dt_check_other');         opts.dt_check_other = 60.0; end
    if ~isfield(opts, 'required_passes_other');  opts.required_passes_other = 1; end
    if ~isfield(opts, 'warmup_other');           opts.warmup_other = 0.0; end
    if ~isfield(opts, 'chunk_other');            opts.chunk_other = 1200.0; end
    if ~isfield(opts, 'tmax_other');             opts.tmax_other = 420.0; end

    if ~isfield(opts, 'max_step');               opts.max_step = 15.0; end
    if ~isfield(opts, 'rtol');                   opts.rtol = 1e-6; end
    if ~isfield(opts, 'atol');                   opts.atol = 1e-9; end
    if ~isfield(opts, 'is_initial');             opts.is_initial = false; end
    if ~isfield(opts, 'max_wall_seconds');       opts.max_wall_seconds = Inf; end
    if ~isfield(opts, 'use_jpattern');           opts.use_jpattern = false; end
    if isempty(opts.max_wall_seconds) || opts.max_wall_seconds <= 0
        opts.max_wall_seconds = Inf;
    end
    opts.use_jpattern = logical(opts.use_jpattern);
end

function status = local_time_up(flag, t_eval, limit)
% OutputFcn for ode15s: stop integrating once the evaluation's time limit is reached.
    if strcmp(flag, 'init') || strcmp(flag, 'done')
        status = false;
    else
        status = toc(t_eval) > limit;
    end
end