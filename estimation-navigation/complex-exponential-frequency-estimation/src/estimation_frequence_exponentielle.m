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
%   aucune (paramètres de simulation définis en tête de script : liste des
%   valeurs de N, w0, theta, sigma2, nombre de valeurs de RSB J, nombre de
%   tirages K, RSB fixé et liste des N pour l'étude en fonction de N).
%
% Sorties :
%   figure 1 : EQM (en dB) des cinq estimateurs, BCR et variance théorique
%              de w2 (en tirets) en fonction du RSB (en dB), un graphique
%              par valeur de N ;
%   figure 2 : EQM (en dB) des cinq estimateurs, BCR et variance théorique
%              de w2 (en tirets) en fonction de N, à RSB fixé (10 dB).
%
% Utilisation :
%   exécuter le script dans MATLAB (aucune donnée externe, aucune boîte à
%   outils requise : seules des fonctions de base sont utilisées).
%   Durée indicative : quelques minutes avec les paramètres par défaut.
%   Le coût est dominé par l'estimateur MV (FFT de 128*N points à chaque
%   tirage) : réduire K, J ou les listes de N pour accélérer l'exécution.
%   Fonction locale en fin de script : MATLAB R2016b ou plus récent.

clear; close all; clc;

%% Paramètres de simulation
listeN = [10 30 100];  % nombres de mesures étudiés (figure du compte rendu : N = 30)
w0     = 0.2;          % pulsation réduite vraie (rad/échantillon)
theta  = pi/4;         % phase du signal (inconnue des estimateurs)
sigma2 = 1;            % variance du bruit complexe

J   = 50;                          % nombre de valeurs de RSB (200 dans le compte rendu)
RSB = 10.^(linspace(-10,10,J)/10); % RSB en linéaire, de -10 dB à +10 dB
K   = 1000;                        % nombre de tirages de Monte-Carlo par point

facteurFFT = 128;                  % bourrage de zéros : FFT de facteurFFT*N points

% Étude en fonction de N à RSB fixé (figure 2)
RSBfixe_dB = 10;                          % RSB fixé (dB)
listeNfixe = [5 10 20 30 50 100 200];     % valeurs de N étudiées

RSB_dB = 10*log10(RSB);
nomsEstimateurs = {'\omega_{MV}','\omega^{(1)}','\omega^{(2)}', ...
                   '\omega^{(3)}','\omega^{(4)}'};

%% Figure 1 : EQM en fonction du RSB, pour chaque valeur de N
figure
for iN = 1:numel(listeN)

    N = listeN(iN);

    % EQM des cinq estimateurs (une ligne par estimateur, une colonne par RSB)
    EQM = eqm_estimateurs(N, w0, theta, sigma2, RSB, K, facteurFFT);

    % Borne de Cramér-Rao et variance théorique de w2
    BCR  = 6./(N*(N^2-1)*RSB);   % = 6*sigma2/(A^2*N*(N^2-1)) avec RSB = A^2/sigma2
    var2 = N*(N+1)/(6*(N-1))*BCR;

    subplot(1,numel(listeN),iN)
    plot(RSB_dB', 10*log10(EQM)', 'LineWidth',1);   % une courbe par estimateur
    hold on
    plot(RSB_dB, 10*log10(BCR),  'k',  'LineWidth',1);
    plot(RSB_dB, 10*log10(var2), 'k--','LineWidth',1);
    grid on
    title(sprintf('EQM des différents estimateurs - N = %d', N))
    xlabel('RSB (dB)','FontSize',12)
    ylabel('10 log_{10}(EQM)','FontSize',12)
    legend([nomsEstimateurs, {'BCR','var(\omega^{(2)}) théorique'}], ...
           'FontSize',8,'Location','southwest')
end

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

figure
semilogx(listeNfixe', 10*log10(EQMn)', 'o-', 'LineWidth',1);   % une courbe par estimateur
hold on
semilogx(listeNfixe, 10*log10(BCRn),  'k',  'LineWidth',1);
semilogx(listeNfixe, 10*log10(var2n), 'k--','LineWidth',1);
grid on
title(sprintf('EQM des différents estimateurs en fonction de N - RSB = %g dB', RSBfixe_dB))
xlabel('N (nombre de mesures)','FontSize',12)
ylabel('10 log_{10}(EQM)','FontSize',12)
legend([nomsEstimateurs, {'BCR','var(\omega^{(2)}) théorique'}], ...
       'FontSize',10,'Location','southwest')

%% Fonction locale : EQM des estimateurs par simulation de Monte-Carlo
function EQM = eqm_estimateurs(N, w0, theta, sigma2, RSB, K, facteurFFT)
% Renvoie la matrice EQM (5 x numel(RSB)) des erreurs quadratiques
% moyennes (en linéaire) des estimateurs wml, w1, w2, w3 et w4, estimées
% sur K tirages pour chaque valeur du RSB.

J  = numel(RSB);
n  = (0:N-1)';                     % indices temporels
Ne = facteurFFT*N;                 % nombre de points de la FFT (bourrage de zéros)
w  = 2*pi*(0:Ne-1)/Ne;             % grille des pulsations de la FFT

% Poids de l'estimateur MV sur les différences de phase, n = 0, ..., N-2
m    = n(1:end-1);
om_n = 6*(m+1).*(N-m-1)/(N*(N^2-1));

% Pré-allocation
EQM = zeros(5,J);
wml = zeros(1,K); w1 = zeros(1,K); w2 = zeros(1,K);
w3  = zeros(1,K); w4 = zeros(1,K);

% Boucle sur les valeurs du RSB
for j = 1:J

    A = sqrt(RSB(j)*sigma2);       % amplitude telle que A^2/sigma2 = RSB

    % Tirages de Monte-Carlo
    for k = 1:K

        u = A*exp(1i*(n*w0 + theta));                    % signal non bruité
        b = sqrt(sigma2/2)*(randn(N,1) + 1i*randn(N,1)); % bruit blanc complexe
        x = u + b;                                       % signal mesuré

        % Produits x*(n)x(n+1) et différences de phase
        delta_xv  = conj(x(1:end-1)).*x(2:end);
        delta_phi = angle(delta_xv);

        w1(k) = om_n'*delta_phi;                 % équation (10)
        w2(k) = sum(delta_phi)/(N-1);            % équation (11)
        w3(k) = angle(om_n'*delta_xv);           % équation (12)
        w4(k) = angle(sum(delta_xv)/(N-1));      % équation (13)

        % Maximum de vraisemblance : maximum du périodogramme
        X = fft(x,Ne);
        [~,indm] = max(abs(X));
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
