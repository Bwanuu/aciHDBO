function JP = py_c3cn_jpattern(ctx, n_random, seed)
% Jacobian sparsity pattern of the C3-CN right-hand side, for odeset('JPattern', JP).
%
% JP(i,j) = 1 if dx_i/dt changes when state x_j is changed, at any of several probe states
% (the initial state and seeded random rescalings of it). With the pattern, ode15s estimates
% the Jacobian with far fewer right-hand-side calls. Used only when opts.use_jpattern = true in
% py_c3cn_simulate_aci_curve_from_ctx (off by default). A dependence the probe states miss
% would only make the Jacobian less accurate (smaller steps), not the solution wrong beyond the
% solver tolerances; the diagonal is always included.

    if nargin < 2 || isempty(n_random); n_random = 4; end
    if nargin < 3 || isempty(seed);     seed = 0;     end

    x0 = max(ctx.Sub0(:), 1e-6);
    n = numel(x0);
    states = x0;
    old_rng = rng;
    rng(double(seed), 'twister');
    for j = 1:n_random
        states(:, end + 1) = x0 .* exp(0.3 * randn(n, 1)); %#ok<AGROW>
    end
    rng(old_rng);

    JP = logical(speye(n));
    for s = 1:size(states, 2)
        x = states(:, s);
        f0 = local_f(x, ctx);
        if isempty(f0)
            continue;
        end
        for j = 1:n
            xp = x;
            xp(j) = x(j) * 1.1 + 1e-9;
            f = local_f(xp, ctx);
            if isempty(f)
                continue;
            end
            JP(:, j) = JP(:, j) | (abs(f - f0) > 0) | (isfinite(f) ~= isfinite(f0));
        end
    end
    JP = sparse(double(JP));
    fprintf('py_c3cn_jpattern: %d of %d Jacobian entries can be non-zero\n', nnz(JP), n * n);
end


function f = local_f(x, ctx)
    try
        out = py_c3cn_rhs_anet(0, x, ctx.Pathway, ctx.Vmax, ctx.K, ctx.K_coef_list);
        f = out(1:end-1);
        f = f(:);
    catch
        f = [];
    end
end
