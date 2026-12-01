function [perfo] = ana_sim(res_sim)

% [perfo] = ana_sim(res_sim);
%--------------------------------------------------------------------------
% Analysis of the simulation results
%--------------------------------------------------------------------------
% res_sim : simulation log (formatted by lire_logs)
%
% perfo.rho   : noise rejection performance rho = var(e)/var(y)
% perfo.rho_end : same index over the last 20% of the horizon (converged
%                 or tracking regime, initial transient excluded)
% perfo.rho_t : sliding-window (10 s) rho in dB versus time
% perfo.sig   : estimated standard deviations (s, y, e, sm, em, u)
% perfo.texte : text summary for display
% perfo.nriG  : norm of the FIR coefficient vector versus time
%--------------------------------------------------------------------------

% -- Extraction from the log --
tab_s   = res_sim.tab_s.values;
tab_y   = res_sim.tab_y.values;
tab_e   = res_sim.tab_e.values;
tab_sm  = res_sim.tab_sm.values;
tab_em  = res_sim.tab_em.values;
tab_u   = res_sim.tab_u.values;
tab_riG = res_sim.tab_riG.values;
tab_t   = res_sim.tab_riG.time;

% -- Standard deviations --
sigs_est = std(tab_s);
sigy_est = std(tab_y);
sigu_est = std(tab_u);
sige_est = std(tab_e);

sigsm_est = std(tab_sm);
sigem_est = std(tab_em);

% -- Performance index --
rho   = (sige_est/sigy_est)^2;
rhodB = 10*log10(rho);

% Same index over the last 20% of the horizon (after the transient)
iend    = round(0.8*length(tab_e))+1:length(tab_e);
rho_end = var(tab_e(iend))/var(tab_y(iend));

% -- Sliding-window performance index (learning curve), 10 s window --
tab_te = res_sim.tab_e.time;
nw     = max(1, round(10/mean(diff(tab_te))));
rho_t.values = 10*log10(movmean(tab_e.^2, nw)./max(movmean(tab_y.^2, nw), eps));
rho_t.time   = tab_te;

% -- Norm of the impulse response riG --
nriG.values = sqrt(sum(tab_riG.*tab_riG, 2));
nriG.time   = tab_t;

% -- Text summary --
texte = [];
texte = add_text(texte, '\bf ANALYSIS:');
texte = add_text(texte, ['    \sigma_s   = ',num2str(sigs_est,2),'    \sigma_y   = ',num2str(sigy_est,2),'    \sigma_e   = ',num2str(sige_est,2)]);
texte = add_text(texte, ['    \sigma_{s_m} = ',num2str(sigsm_est,2),'    \sigma_u   = ',num2str(sigu_est,2),'    \sigma_{e_m} = ',num2str(sigem_est,2)]);
texte = add_text(texte, ['    \rho = ',num2str(rho,2),'  = ',num2str(rhodB,3),' [dB]',...
                          '    (last 20%: ',num2str(10*log10(rho_end),3),' dB)']);

% -- Outputs --
perfo.rho   = rho;
perfo.rho_end = rho_end;
perfo.rho_t = rho_t;
perfo.sig   = struct('s', sigs_est, 'y', sigy_est, 'e', sige_est, ...
                     'sm', sigsm_est, 'em', sigem_est, 'u', sigu_est);
perfo.texte = texte;
perfo.nriG  = nriG;
