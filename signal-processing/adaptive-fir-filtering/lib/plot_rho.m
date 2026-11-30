function plot_rho(spec_sim, perfo, simu)

% plot_rho(spec_sim, perfo, simu);
%--------------------------------------------------------------------------
% Plot of the performance index rho versus the swept parameter
% (sigma_bs, sigma_be or mu) and of the norm of the FIR coefficients
%--------------------------------------------------------------------------

tab_sigbe = spec_sim.tab_sigbe;
tab_sigbs = spec_sim.tab_sigbs;
tab_mu    = spec_sim.tab_mu;
Nrho      = spec_sim.Nrho;
Npts      = length(perfo(1).nriG.time);

tab_rho  = zeros(Nrho, 1);
tab_nriG = zeros(Npts, Nrho);
tab_t    = perfo(1).nriG.time;

for k = 1:Nrho
    tab_rho(k,1)  = perfo(k).rho;
    tab_nriG(:,k) = perfo(k).nriG.values;
end

tab_rhodB = 10*log10(tab_rho);

% Which parameter was swept?
vbe = std(tab_sigbe) > eps;
vbs = std(tab_sigbs) > eps;
vmu = std(tab_mu)    > eps;

if isequal([vbe vbs vmu], [false true false])
    tab_par = tab_sigbs;  nom_par = '\sigma_{b_s}';
elseif isequal([vbe vbs vmu], [true false false])
    tab_par = tab_sigbe;  nom_par = '\sigma_{b_e}';
elseif isequal([vbe vbs vmu], [false false true])
    tab_par = tab_mu;     nom_par = '\mu';
else
    warning('plot_rho: exactly one parameter must be swept; no plot produced.');
    return
end

figure_position(0.6, 0.6, 0, 0.5);

subplot(221);
plot(tab_par, tab_rho, 'b-'); grid on;
xlabel(['\bf Performance: \rho( ', nom_par, ' )']);

subplot(222);
plot(tab_par, tab_rhodB, 'b-'); grid on;
xlabel(['\bf Performance: \rho( ', nom_par, ' ) [dB]']);

subplot(223);
plot(tab_t, tab_nriG, 'b-'); grid on;
xlabel('\bf ||riG||(t): norm of the FIR coefficients');

subplot_text(224, simu.texte);
