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
%   sigma2, en fonction du rapport signal sur bruit RSB = A^2/sigma2.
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
%   Les EQM sont comparées à la borne de Cramér-Rao (BCR) :
%       BCR = 6*sigma2 / (A^2 * N * (N^2-1)).
%
% Entrées :
%   aucune (paramètres de simulation définis en tête de script : N, w0,
%   theta, sigma2, nombre de valeurs de RSB J, nombre de tirages K).
%
% Sorties :
%   une figure : EQM (en dB) des cinq estimateurs et BCR en fonction du
%   RSB (en dB).
%
% Utilisation :
%   exécuter le script dans MATLAB (aucune donnée externe, aucune boîte à
%   outils requise : seules des fonctions de base sont utilisées).
%   Durée indicative : de quelques secondes à quelques minutes selon N.

clear; close all; clc;

%% Paramètres de simulation
N      = 30;      % nombre de mesures (figure du compte rendu : N = 30 ; N = 100 également testé)
w0     = 0.2;     % pulsation réduite vraie (rad/échantillon)
theta  = pi/4;    % phase du signal (inconnue des estimateurs)
sigma2 = 1;       % variance du bruit complexe

J   = 200;                         % nombre de valeurs de RSB
RSB = 10.^(linspace(-10,10,J)/10); % RSB en linéaire, de -10 dB à +10 dB
K   = 1000;                        % nombre de tirages de Monte-Carlo par RSB

n  = (0:N-1)';                     % indices temporels
Ne = 128*N;                        % nombre de points de la FFT (bourrage de zéros)
w  = 2*pi*(0:Ne-1)/Ne;             % grille des pulsations de la FFT

% Poids de l'estimateur MV sur les différences de phase, n = 0, ..., N-2
m    = n(1:end-1);
om_n = 6*(m+1).*(N-m-1)/(N*(N^2-1));

% Pré-allocation
eqml = zeros(1,J); eq1 = zeros(1,J); eq2 = zeros(1,J);
eq3  = zeros(1,J); eq4 = zeros(1,J);
wml  = zeros(1,K); w1  = zeros(1,K); w2  = zeros(1,K);
w3   = zeros(1,K); w4  = zeros(1,K);

%% Boucle sur les valeurs du RSB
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

    % Erreurs quadratiques moyennes (en dB)
    eqml(j) = 10*log10(mean((wml - w0).^2));
    eq1(j)  = 10*log10(mean((w1  - w0).^2));
    eq2(j)  = 10*log10(mean((w2  - w0).^2));
    eq3(j)  = 10*log10(mean((w3  - w0).^2));
    eq4(j)  = 10*log10(mean((w4  - w0).^2));
end

%% Borne de Cramér-Rao et tracé
BCR    = 6./(N*(N^2-1)*RSB);   % = 6*sigma2/(A^2*N*(N^2-1)) avec RSB = A^2/sigma2
RSB_dB = 10*log10(RSB);

figure
plot(RSB_dB,eqml, RSB_dB,eq1, RSB_dB,eq2, RSB_dB,eq3, RSB_dB,eq4, ...
     RSB_dB,10*log10(BCR), 'LineWidth',1);
grid on
title(sprintf('EQM des différents estimateurs - N = %d', N))
xlabel('RSB (dB)','FontSize',12)
ylabel('10 log_{10}(EQM)','FontSize',12)
legend('\omega_{MV}','\omega^{(1)}','\omega^{(2)}','\omega^{(3)}','\omega^{(4)}', ...
       'BCR','FontSize',10)
