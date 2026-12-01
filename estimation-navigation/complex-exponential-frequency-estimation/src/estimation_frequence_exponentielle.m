%% ESTIMATION DE LA FRÉQUENCE D'UNE EXPONENTIELLE COMPLEXE
%
% BE Estimation - Filière SISY - ISAE-SUPAERO (2022)
% Auteurs : Santo Mancuso, Vincenzo Cavalieri
%
% Objet :
%   Comparer, par simulation de Monte-Carlo, l'erreur quadratique moyenne
%   (EQM) de plusieurs estimateurs de la pulsation w0 du signal
%       x(n) = A*exp(1i*(n*w0 + theta)) + b(n),   n = 0, ..., N-1,
%   où b(n) est un bruit blanc complexe gaussien circulaire de variance
%   sigma2, en fonction du rapport signal sur bruit RSB = A^2/sigma2 et du
%   nombre de mesures N (section 3 de l'énoncé).
%
%   Estimateurs comparés :
%     wml : maximum de vraisemblance (maximum du périodogramme, calculé par
%           FFT avec bourrage de zéros), équation (2) de l'énoncé ;
%     w1  : MV utilisant les différences de phase (bruit de phase coloré),
%           w1 = sum_n w(n)*phi[x*(n)x(n+1)],          équation (10) ;
%     w2  : moyenne simple des différences de phase,   équation (11) ;
%     w3  : phase de la somme pondérée des x*(n)x(n+1), équation (12) ;
%     w4  : phase de la moyenne des x*(n)x(n+1),        équation (13) ;
%   avec les poids w(n) = 6*(n+1)*(N-n-1) / (N*(N^2-1)), n = 0, ..., N-2.
%   Les EQM sont comparées à la borne de Cramér-Rao (BCR), égale à la
%   variance théorique de w1 à fort RSB, et à la variance théorique de w2 :
%       BCR     = 6*sigma2 / (A^2 * N * (N^2-1)),
%       var(w2) = N*(N+1)/(6*(N-1)) * BCR = sigma2 / (A^2 * (N-1)^2).
%
% Entrées :
%   aucune (paramètres de simulation définis en tête de script : graine du
%   générateur aléatoire, liste des valeurs de N, w0, theta, sigma2, nombre
%   de valeurs de RSB J, nombre de tirages K, RSB fixé et liste des N pour
%   l'étude en fonction de N, option SAVE_FIGURES).
%
% Sorties :
%   figure 1 : EQM (en dB) des cinq estimateurs, BCR et variance théorique
%              de w2 (en tirets) en fonction du RSB (en dB), un graphique
%              par valeur de N ;
%   figure 2 : EQM (en dB) des cinq estimateurs, BCR et variance théorique
%              de w2 (en tirets) en fonction de N, à RSB fixé (10 dB) ;
%   fenêtre de commande : tableaux des EQM (dB) à -10, -5, 0, 5 et 10 dB
%              pour chaque N, seuil du MV, rapports EQM / théorie à fort
%              RSB et tableau des EQM en fonction de N ;
%   figures/*.png : uniquement si SAVE_FIGURES = true.
%
% Utilisation :
%   exécuter le script dans MATLAB (aucune donnée externe, aucune boîte à
%   outils requise : seules des fonctions de base sont utilisées).
%   Le coût est dominé par l'estimateur MV (FFT de 128*N points à chaque
%   tirage) : réduire K, J ou les listes de N pour accélérer l'exécution.
%   Fonction locale en fin de script : MATLAB R2016b ou plus récent.

clear; close all; clc;

%% Paramètres de simulation
graine       = 1;      % graine du générateur aléatoire (résultats reproductibles)
SAVE_FIGURES = false;  % true : enregistre les figures (PNG) dans le dossier figures/
seuilMV_dB   = 3;      % seuil : RSB au-delà duquel l'EQM reste < BCR + seuilMV_dB
listeN = [10 30 100];  % nombres de mesures étudiés (figure 1)
w0     = 0.2;          % pulsation réduite vraie (rad/échantillon)
theta  = pi/4;         % phase du signal (inconnue des estimateurs)
sigma2 = 1;            % variance du bruit complexe

J   = 81;                          % nombre de valeurs de RSB (pas de 0,25 dB)
RSB = 10.^(linspace(-10,10,J)/10); % RSB en linéaire, de -10 dB à +10 dB
K   = 2000;                        % nombre de tirages de Monte-Carlo par point

facteurFFT = 128;                  % bourrage de zéros : FFT de facteurFFT*N points

% Étude en fonction de N à RSB fixé (figure 2)
RSBfixe_dB = 10;                          % RSB fixé (dB)
listeNfixe = [5 10 20 30 50 100 200];     % valeurs de N étudiées

RSB_dB = linspace(-10,10,J);
rng(graine);
tDebut = tic;
nomsEstimateurs = {'\omega_{MV}','\omega^{(1)}','\omega^{(2)}', ...
                   '\omega^{(3)}','\omega^{(4)}'};

%% Figure 1 : EQM en fonction du RSB, pour chaque valeur de N
couleurs = lines(5);
fig1 = figure('Position',[50 50 1400 560]);
tl = tiledlayout(1,numel(listeN),'TileSpacing','compact','Padding','compact');
for iN = 1:numel(listeN)

    N = listeN(iN);

    % EQM des cinq estimateurs (une ligne par estimateur, une colonne par RSB)
    EQM = eqm_estimateurs(N, w0, theta, sigma2, RSB, K, facteurFFT);

    % Borne de Cramér-Rao et variance théorique de w2
    BCR  = 6./(N*(N^2-1)*RSB);   % = 6*sigma2/(A^2*N*(N^2-1)) avec RSB = A^2/sigma2
    var2 = N*(N+1)/(6*(N-1))*BCR;

    nexttile
    hold on
    for e = 1:5                                       % une courbe par estimateur
        plot(RSB_dB, 10*log10(EQM(e,:)), 'Color',couleurs(e,:), 'LineWidth',1.2);
    end
    plot(RSB_dB, 10*log10(BCR),  'k',  'LineWidth',1.5);
    plot(RSB_dB, 10*log10(var2), 'k--','LineWidth',1.5);
    hold off
    grid on
    box on
    xlim([RSB_dB(1) RSB_dB(end)])
    title(sprintf('N = %d', N))
    xlabel('RSB (dB)','FontSize',11)
    ylabel('EQM (dB, rad^2)','FontSize',11)
    if iN == 1
        lgd = legend([nomsEstimateurs, {'BCR','var(\omega^{(2)}) théorique'}], ...
                     'FontSize',10,'Orientation','horizontal');
        lgd.Layout.Tile = 'south';
    end

    % Seuils du MV et de w1 : plus petit RSB à partir duquel l'EQM reste à
    % moins de seuilMV_dB de la BCR pour tous les RSB supérieurs
    seuil = zeros(1,2);
    for e = 1:2
        proche = 10*log10(EQM(e,:)./BCR) < seuilMV_dB;
        iSeuil = find(~proche, 1, 'last') + 1;
        if isempty(iSeuil), iSeuil = 1; end
        if iSeuil <= J
            seuil(e) = RSB_dB(iSeuil);
        else
            seuil(e) = NaN;         % seuil non atteint dans la plage de RSB
        end
    end

    % Affichage des résultats numériques
    fprintf('\n=== EQM en fonction du RSB, N = %d (K = %d tirages) ===\n', N, K);
    fprintf('%8s %9s %9s %9s %9s %9s %9s %11s\n', 'RSB(dB)', 'MV', 'w1', 'w2', ...
            'w3', 'w4', 'BCR', 'var(w2) th');
    for r = [-10 -5 0 5 10]
        [~, j] = min(abs(RSB_dB - r));
        fprintf('%8.1f %9.2f %9.2f %9.2f %9.2f %9.2f %9.2f %11.2f\n', RSB_dB(j), ...
                10*log10(EQM(:,j)), 10*log10(BCR(j)), 10*log10(var2(j)));
    end
    fprintf(['Seuils (EQM < BCR + %g dB pour tout RSB supérieur, NaN : non atteint) : ' ...
             'MV = %.2f dB, w1 = %.2f dB\n'], seuilMV_dB, seuil);
    fprintf(['RSB = %g dB, rapports EQM / théorie : MV/BCR = %.2f, w1/BCR = %.2f, ' ...
             'w2/var(w2) = %.2f, w3/BCR = %.2f, w4/BCR = %.2f\n'], RSB_dB(end), ...
            EQM(1,end)/BCR(end), EQM(2,end)/BCR(end), EQM(3,end)/var2(end), ...
            EQM(4,end)/BCR(end), EQM(5,end)/BCR(end));
end
title(tl, 'EQM des estimateurs de \omega_0 en fonction du RSB')

%% Figure 2 : EQM en fonction de N, à RSB fixé
RSBfixe = 10^(RSBfixe_dB/10);
EQMn    = zeros(5,numel(listeNfixe));

for iN = 1:numel(listeNfixe)
    EQMn(:,iN) = eqm_estimateurs(listeNfixe(iN), w0, theta, sigma2, ...
                                 RSBfixe, K, facteurFFT);
end

% Borne de Cramér-Rao et variance théorique de w2 en fonction de N
BCRn  = 6./(listeNfixe.*(listeNfixe.^2-1)*RSBfixe);
var2n = listeNfixe.*(listeNfixe+1)./(6*(listeNfixe-1)).*BCRn;

fig2 = figure('Position',[50 50 800 550]);
hold on
for e = 1:5                                           % une courbe par estimateur
    plot(listeNfixe, 10*log10(EQMn(e,:)), 'o-', 'Color',couleurs(e,:), 'LineWidth',1.2);
end
plot(listeNfixe, 10*log10(BCRn),  'k',  'LineWidth',1.5);
plot(listeNfixe, 10*log10(var2n), 'k--','LineWidth',1.5);
hold off
set(gca,'XScale','log')
grid on
box on
xlim([listeNfixe(1) listeNfixe(end)])
title(sprintf('EQM des estimateurs en fonction de N - RSB = %g dB', RSBfixe_dB))
xlabel('N (nombre de mesures)','FontSize',11)
ylabel('EQM (dB, rad^2)','FontSize',11)
legend([nomsEstimateurs, {'BCR','var(\omega^{(2)}) théorique'}], ...
       'FontSize',10,'Location','southwest')

fprintf('\n=== EQM en fonction de N, RSB = %g dB (K = %d tirages) ===\n', RSBfixe_dB, K);
fprintf('%6s %9s %9s %9s %9s %9s %9s %11s %14s\n', 'N', 'MV', 'w1', 'w2', 'w3', 'w4', ...
        'BCR', 'var(w2) th', 'var2/BCR th');
for iN = 1:numel(listeNfixe)
    fprintf('%6d %9.2f %9.2f %9.2f %9.2f %9.2f %9.2f %11.2f %14.2f\n', listeNfixe(iN), ...
            10*log10(EQMn(:,iN)), 10*log10(BCRn(iN)), 10*log10(var2n(iN)), var2n(iN)/BCRn(iN));
end
fprintf('\nDurée totale de la simulation : %.1f s\n', toc(tDebut));

%% Enregistrement des figures (optionnel)
if SAVE_FIGURES
    dossierFig = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
    if ~exist(dossierFig, 'dir')
        mkdir(dossierFig);
    end
    exportgraphics(fig1, fullfile(dossierFig, 'eqm_vs_rsb.png'), 'Resolution', 110);
    exportgraphics(fig2, fullfile(dossierFig, 'eqm_vs_n.png'),   'Resolution', 110);
    fprintf('Figures enregistrées dans %s\n', dossierFig);
end

%% Fonction locale : EQM des estimateurs par simulation de Monte-Carlo
function EQM = eqm_estimateurs(N, w0, theta, sigma2, RSB, K, facteurFFT)
% Renvoie la matrice EQM (5 x numel(RSB)) des erreurs quadratiques
% moyennes (en linéaire) des estimateurs wml, w1, w2, w3 et w4, estimées
% sur K tirages pour chaque valeur du RSB.

J  = numel(RSB);
n  = (0:N-1)';                     % indices temporels
Ne = facteurFFT*N;                 % nombre de points de la FFT (bourrage de zéros)
w  = 2*pi*(0:Ne-1)/Ne;             % grille des pulsations de la FFT
w(w > pi) = w(w > pi) - 2*pi;      % ramenée dans ]-pi, pi], comme les estimateurs de phase

% Poids de l'estimateur MV sur les différences de phase, n = 0, ..., N-2
m    = n(1:end-1);
om_n = 6*(m+1).*(N-m-1)/(N*(N^2-1));

% Les K tirages sont traités par blocs de colonnes (un tirage par
% colonne), pour limiter la mémoire occupée par les FFT
tailleBloc = max(1, floor(4e6/Ne));

% Pré-allocation
EQM = zeros(5,J);
wml = zeros(1,K); w1 = zeros(1,K); w2 = zeros(1,K);
w3  = zeros(1,K); w4 = zeros(1,K);

% Boucle sur les valeurs du RSB
for j = 1:J

    A = sqrt(RSB(j)*sigma2);       % amplitude telle que A^2/sigma2 = RSB
    u = A*exp(1i*(n*w0 + theta));  % signal non bruité

    % Tirages de Monte-Carlo, par blocs de colonnes
    for k0 = 1:tailleBloc:K
        k  = k0:min(k0+tailleBloc-1, K);
        Kb = numel(k);

        b = sqrt(sigma2/2)*(randn(N,Kb) + 1i*randn(N,Kb)); % bruit blanc complexe
        x = u + b;                                         % signaux mesurés (N x Kb)

        % Produits x*(n)x(n+1) et différences de phase
        delta_xv  = conj(x(1:end-1,:)).*x(2:end,:);
        delta_phi = angle(delta_xv);

        w1(k) = om_n'*delta_phi;                 % équation (10)
        w2(k) = sum(delta_phi,1)/(N-1);          % équation (11)
        w3(k) = angle(om_n'*delta_xv);           % équation (12)
        w4(k) = angle(sum(delta_xv,1)/(N-1));    % équation (13)

        % Maximum de vraisemblance : maximum du périodogramme
        X = fft(x,Ne);
        [~,indm] = max(abs(X),[],1);
        wml(k) = w(indm);
    end

    % Erreurs quadratiques moyennes
    EQM(1,j) = mean((wml - w0).^2);
    EQM(2,j) = mean((w1  - w0).^2);
    EQM(3,j) = mean((w2  - w0).^2);
    EQM(4,j) = mean((w3  - w0).^2);
    EQM(5,j) = mean((w4  - w0).^2);
end
end
