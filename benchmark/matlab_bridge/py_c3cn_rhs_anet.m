function out = py_c3cn_rhs_anet(t, Sub, Pathway, Vmax, K, K_coef_list)
% Return [dxdt; anet] with minimal side-effects and no runaway globals.
global OLD_TIME TIME_N VEL Gas_exchange_rate constant_flux Net_Photo_rate_last
OLD_TIME = t;
TIME_N = 1;
VEL = [];
Gas_exchange_rate = [];
constant_flux = [];
Net_Photo_rate_last = NaN;
dxdt = C3_CN_MB(t, Sub, Pathway, Vmax, K, K_coef_list);
anet = Net_Photo_rate_last;  % set inside C3_CN_MB
out = [dxdt(:); anet];
end
