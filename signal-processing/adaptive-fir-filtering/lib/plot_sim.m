function plot_sim(res_sim, simu, perfo)

% plot_sim(res_sim, simu, perfo);
%--------------------------------------------------------------------------
% Plot of the time histories of one simulation
%--------------------------------------------------------------------------

% -- Extraction from the log --
tab_s   = res_sim.tab_s;
tab_y   = res_sim.tab_y;
tab_e   = res_sim.tab_e;
tab_sm  = res_sim.tab_sm;
tab_em  = res_sim.tab_em;
tab_u   = res_sim.tab_u;
tab_riG = res_sim.tab_riG;

figure_position(0.9, 0.9, 0.5, 0.5);

subplot(331);
plot(tab_s.time, tab_s.values); grid on;
xlabel('\bf s(t): emitted noise');

subplot(332);
plot(tab_y.time, tab_y.values); grid on;
xlabel('\bf y(t): transmitted noise');

subplot(333);
plot(tab_e.time, tab_e.values); grid on;
xlabel('\bf e(t): residual noise');

subplot(334);
plot(tab_sm.time, tab_sm.values); grid on;
xlabel('\bf s_m(t): measured emitted noise');

subplot(335);
plot(tab_u.time, tab_u.values); grid on;
xlabel('\bf u(t): anti-noise');

subplot(336);
plot(tab_em.time, tab_em.values); grid on;
xlabel('\bf e_m(t): measured residual noise');

subplot(337);
riG  = tab_riG.values;
nriG = sum(riG.*riG, 2);
plot(tab_riG.time, nriG); grid on;
xlabel('\bf ||\theta||^2(t): squared norm of the FIR coefficients');

texte = add_text(' ', simu.texte);
subplot_text(3, 3, 8, texte);

texte = add_text(' ', perfo.texte);
texte = add_text(' ', texte);
subplot_text(3, 3, 9, texte);
