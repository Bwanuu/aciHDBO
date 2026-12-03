function n = py_c3cn_set_selection(k_lin_idx, vmax_idx)
% Set the trainable parameters. The candidate vector is
%     theta = [K(k_lin_idx); Vmax(vmax_idx)]
% k_lin_idx : MATLAB linear (column-major) indices into K
% vmax_idx  : indices into Vmax
% The indices come from the parameter table built in c3cn_problem.py.

    global C3CN_CTX
    if isempty(C3CN_CTX)
        error('py_c3cn_set_selection:NoContext', 'Call py_c3cn_init first.');
    end

    k_lin_idx = double(k_lin_idx(:));
    vmax_idx = double(vmax_idx(:));

    if any(k_lin_idx < 1) || any(k_lin_idx > numel(C3CN_CTX.K)) || any(k_lin_idx ~= round(k_lin_idx))
        error('py_c3cn_set_selection:BadK', 'A K index is out of range or not an integer.');
    end
    if any(vmax_idx < 1) || any(vmax_idx > numel(C3CN_CTX.Vmax)) || any(vmax_idx ~= round(vmax_idx))
        error('py_c3cn_set_selection:BadVmax', 'A Vmax index is out of range or not an integer.');
    end
    if numel(unique(k_lin_idx)) ~= numel(k_lin_idx) || numel(unique(vmax_idx)) ~= numel(vmax_idx)
        error('py_c3cn_set_selection:Duplicate', 'Duplicate indices in the selection.');
    end

    vals = [reshape(C3CN_CTX.K(k_lin_idx), [], 1); reshape(C3CN_CTX.Vmax(vmax_idx), [], 1)];
    if isempty(vals)
        error('py_c3cn_set_selection:Empty', 'No trainable parameters selected.');
    end
    if any(vals <= 0)
        error('py_c3cn_set_selection:NonPositive', ...
            'Selected parameters must be > 0 for log-space search (%d are not).', sum(vals <= 0));
    end

    C3CN_CTX.train_lin_idx = k_lin_idx;
    C3CN_CTX.train_vmax_idx = vmax_idx;
    C3CN_CTX.n_train_k = numel(k_lin_idx);
    C3CN_CTX.n_train_vmax = numel(vmax_idx);
    C3CN_CTX.train_values0 = vals;
    n = numel(vals);
end
