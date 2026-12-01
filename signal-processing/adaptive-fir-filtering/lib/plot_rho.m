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
tab_rhoend_dB = 10*log10([perfo.rho_end]');

% Which parameter was swept?
vbe = std(tab_sigbe) > eps;
vbs = std(tab_sigbs) > eps;
vmu = std(tab_mu)    > eps;

if isequal([vbe vbs vmu], [false true false])
    tab_par = tab_sigbs;  nom_par = '\sigma_{b_s}';
elseif isequal([vbe vbs vmu], [true false false])
    tab_par = tab_sigbe;  nom_par = '\sigma_{b_e}';
elseif isequal([vbe vbs vmu], [false false true])
    tab_par = tab_mu;     nom_par = simu.nom_mu;
else
    warning('plot_rho: exactly one parameter must be swept; no plot produced.');
    return
end

figure_position(0.6, 0.6, 0, 0.5);

% Diverged cases (rho > +20 dB, e.g. LMS beyond its stability limit) are
% drawn at the top of the axes with a red cross
rho_max_dB = 20;
idiv = ~(tab_rhodB <= rho_max_dB);

subplot(221);
plot(tab_par(~idiv), tab_rho(~idiv), 'b.-'); grid on;
xlabel(['\bf Performance: \rho( ', nom_par, ' )']);

subplot(222);
plot(tab_par, min(tab_rhodB, rho_max_dB), 'b.-', ...
     tab_par, min(tab_rhoend_dB, rho_max_dB), 'r.--'); grid on;
leg = {'whole horizon', 'last 20% of horizon'};
if any(idiv)
    hold on;
    plot(tab_par(idiv), rho_max_dB*ones(nnz(idiv), 1), 'rx', 'MarkerSize', 10, 'LineWidth', 1.5);
    leg{end+1} = sprintf('diverged (\\rho > %d dB)', rho_max_dB);
end
legend(leg, 'Location', 'best');
xlabel(['\bf Performance: \rho( ', nom_par, ' ) [dB]']);

subplot(223);
plot(tab_t, tab_nriG(:, ~idiv), 'b-'); grid on;
xlabel('\bf ||riG||(t): norm of the FIR coefficients');

subplot_text(224, simu.texte);
