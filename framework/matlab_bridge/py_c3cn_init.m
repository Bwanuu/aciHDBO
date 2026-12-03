function info = py_c3cn_init(CO2_ppm, O2_chl_mM, Light, Pathway)
% Build the base C3-CN model exactly as C3_CN_Drive.m does and keep it inside MATLAB.
%
% The model context is stored in the global C3CN_CTX. Python then sends only the parameter
% vector for each evaluation, instead of converting the whole context struct between Python
% and MATLAB every time.
%
% Parameter selection is no longer done here: c3cn_problem.py builds a parameter table from
% the model itself (names, classes, reactions, pathways, effect on the model) and passes the
% chosen K and Vmax indices to py_c3cn_set_selection.
%
% Returns, for Python: the base K, Vmax and Sub0, and their sizes.

    global C3CN_CTX

    if nargin < 1 || isempty(CO2_ppm);   CO2_ppm = 400;      end
    if nargin < 2 || isempty(O2_chl_mM); O2_chl_mM = 0.2640; end
    if nargin < 3 || isempty(Light);     Light = 1500;       end
    if nargin < 4 || isempty(Pathway);   Pathway = 5;        end

    % ppm -> chloroplast CO2 (mM), as in C3_CN_Drive.m
    CO2_chl_Cc = (double(CO2_ppm) / 400) * 0.012;

    [Sub0, K, Vmax] = C3_CN_Ini(CO2_chl_Cc, double(O2_chl_mM), double(Light));

    % As in C3_CN_Drive.m
    Sub0(109) = 25;   % mM NO3_out
    Sub0(110) = 2;    % mM NH4_out

    coef_list = C3_CN_coef_list();
    Vmax = Vmax .* coef_list(1, 1:140);    % GA-optimized Vmax scaling (C3_CN_Drive.m)
    K_coef_list = coef_list(141:end);      % applied to K inside C3_CN_MB.m

    ctx = struct();
    ctx.Sub0 = Sub0(:);
    ctx.K = K;
    ctx.Vmax = Vmax;
    ctx.K_coef_list = K_coef_list;
    ctx.Pathway = double(Pathway);
    ctx.CO2_STATE_INDEX = 22;              % MATLAB indexing; CO2_chl has dx/dt = 0 in C3_CN_MB.m
    ctx.CO2_ppm_base = double(CO2_ppm);
    ctx.O2_chl_mM = double(O2_chl_mM);
    ctx.Light = double(Light);

    % Set later by py_c3cn_set_selection
    ctx.train_lin_idx = zeros(0, 1);
    ctx.train_vmax_idx = zeros(0, 1);
    ctx.n_train_k = 0;
    ctx.n_train_vmax = 0;
    ctx.train_values0 = zeros(0, 1);

    % Optional Jacobian sparsity pattern (py_c3cn_jpattern), computed on first use
    ctx.JPattern = [];

    C3CN_CTX = ctx;

    info = struct();
    info.K = K;
    info.Vmax = Vmax;
    info.Sub0 = Sub0(:);
    info.K_shape = size(K);
    info.Vmax_shape = size(Vmax);
    info.n_states = numel(Sub0);

    fprintf('py_c3cn_init: CO2 %.1f ppm | O2 %.4f mM | light %.1f | pathway %d | K %d x %d | Vmax %d | states %d\n', ...
        double(CO2_ppm), double(O2_chl_mM), double(Light), double(Pathway), size(K, 1), size(K, 2), ...
        numel(Vmax), numel(Sub0));
end
