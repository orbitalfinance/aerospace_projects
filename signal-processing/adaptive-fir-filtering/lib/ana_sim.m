function [perfo] = ana_sim(res_sim)

% [perfo] = ana_sim(res_sim);
%--------------------------------------------------------------------------
% Analysis of the simulation results
%--------------------------------------------------------------------------
% res_sim : simulation log (formatted by lire_logs)
%
% perfo.rho   : noise rejection performance rho = var(e)/var(y)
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

% -- Norm of the impulse response riG --
nriG.values = sqrt(sum(tab_riG.*tab_riG, 2));
nriG.time   = tab_t;

% -- Text summary --
texte = [];
texte = add_text(texte, '\bf ANALYSIS:');
texte = add_text(texte, ['    \sigma_s   = ',num2str(sigs_est,2),'    \sigma_y   = ',num2str(sigy_est,2),'    \sigma_e   = ',num2str(sige_est,2)]);
texte = add_text(texte, ['    \sigma_{s_m} = ',num2str(sigsm_est,2),'    \sigma_u   = ',num2str(sigu_est,2),'    \sigma_{e_m} = ',num2str(sigem_est,2)]);
texte = add_text(texte, ['    \rho = ',num2str(rho,2),'  = ',num2str(rhodB,2),' [dB]']);

% -- Outputs --
perfo.rho   = rho;
perfo.texte = texte;
perfo.nriG  = nriG;
