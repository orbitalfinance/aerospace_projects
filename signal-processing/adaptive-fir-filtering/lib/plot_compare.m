function plot_compare(spec_list, perfo_list, titre)

% plot_compare(spec_list, perfo_list, titre);
%--------------------------------------------------------------------------
% Overlay of the results of the runs of one study
%--------------------------------------------------------------------------
% spec_list  : 1 x R struct array of run specifications (from specif_simu);
%              spec_list(r).label is used in the legend
% perfo_list : 1 x R cell array, perfo_list{r} = perfo of run r (eval_perf)
% titre      : figure title
%
% If every run is a single simulation, the learning curves (sliding rho
% in dB) and the norms of the FIR coefficients are overlaid. Otherwise
% rho [dB] is plotted versus the swept parameter for every run (solid:
% whole horizon, dashed: last 20% of the horizon), clipped at +20 dB.
%--------------------------------------------------------------------------

R    = numel(spec_list);
cols = lines(R);
labels = {spec_list.label};

figure('Position', [100 100 1100 420]);

if all([spec_list.Nrho] == 1)
    subplot(121); hold on;
    for r = 1:R
        p = perfo_list{r};
        plot(p.rho_t.time, p.rho_t.values, 'Color', cols(r,:), 'LineWidth', 1.2);
    end
    grid on; xlabel('time [s]'); ylabel('\rho(t) [dB] (10 s window)');
    legend(labels, 'Location', 'best', 'Interpreter', 'tex');
    title('Learning curves');

    subplot(122); hold on;
    for r = 1:R
        p = perfo_list{r};
        plot(p.nriG.time, p.nriG.values, 'Color', cols(r,:), 'LineWidth', 1.2);
    end
    grid on; xlabel('time [s]'); ylabel('||\theta||(t)');
    legend(labels, 'Location', 'best', 'Interpreter', 'tex');
    title('Norm of the FIR coefficients');
else
    subplot(121); hold on;
    for r = 1:R
        [tab_par, nom_par] = swept_param(spec_list(r));
        plot(tab_par, min(10*log10([perfo_list{r}.rho]), 20), '.-', 'Color', cols(r,:), 'LineWidth', 1.2);
    end
    grid on; xlabel(nom_par); ylabel('\rho [dB]');
    legend(labels, 'Location', 'best', 'Interpreter', 'tex');
    title('\rho over the whole horizon');

    subplot(122); hold on;
    for r = 1:R
        tab_par = swept_param(spec_list(r));
        plot(tab_par, min(10*log10([perfo_list{r}.rho_end]), 20), '.--', 'Color', cols(r,:), 'LineWidth', 1.2);
    end
    grid on; xlabel(nom_par); ylabel('\rho [dB]');
    legend(labels, 'Location', 'best', 'Interpreter', 'tex');
    title('\rho over the last 20% of the horizon');
end
sgtitle(titre, 'FontWeight', 'bold');
end

%--------------------------------------------------------------------------
function [tab_par, nom_par] = swept_param(spec)
% Swept parameter of one run (same rule as plot_rho)
if numel(spec.tab_sigbs) > 1
    tab_par = spec.tab_sigbs;  nom_par = '\sigma_{b_s}';
elseif numel(spec.tab_sigbe) > 1
    tab_par = spec.tab_sigbe;  nom_par = '\sigma_{b_e}';
else
    tab_par = spec.tab_mu;
    if strcmp(spec.algo, 'RLS'), nom_par = '\lambda'; else, nom_par = '\mu'; end
end
tab_par = tab_par(:)';
end
