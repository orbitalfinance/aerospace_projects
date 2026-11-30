%% IDENTIFICATION PARAMÉTRIQUE DES MODES DE FLOTTEMENT PAR UNE MÉTHODE SPECTRALE
%
% BE2 Modélisation - ISAE-SUPAERO (2022)
% Auteurs : Santo Mancuso, Vincenzo Cavalieri
%
% Objet :
%   1) Analyse spectrale par la technique du périodogramme :
%      - autocorrélation d'un bruit pseudo-blanc gaussien de variance 2 ;
%      - périodogramme d'une sinusoïde (2,4 Hz) non bruitée puis bruitée ;
%      - moyenne et écart type du périodogramme sur 500 simulations.
%   2) Identification non paramétrique de la fonction de transfert d'un
%      modèle aéroélastique d'avion (5 modes, échantillonné à 128 Hz) dans
%      la bande 1-4 Hz :
%      - réponse du modèle de référence à un bruit blanc, comparaison de la
%        variance de sortie mesurée et théorique (équation de Lyapunov) ;
%      - gain et phase de la fonction de transfert du modèle discret ;
%      - estimation spectrale de la fonction de transfert par la méthode
%        de Welch (100 tirages), avec bruit de mesure (S/B = 5).
%
% Entrées :
%   ../data/DataBE2.mat : modèle d'état continu de référence sysref5 (ss).
%   Paramètres de la méthode de Welch réglables en section 2.3 : longueur
%   des segments N, fenêtre de pondération WP, recouvrement R, présence du
%   bruit de mesure (avecBruitMesure).
%
% Sorties :
%   figures (signaux temporels, autocorrélation, DSP, gain et phase) et
%   affichage dans la console de la puissance de la sinusoïde et des
%   variances de sortie mesurée et théorique.
%
% Utilisation :
%   exécuter le script depuis n'importe quel répertoire (les chemins sont
%   relatifs à l'emplacement du script).
%   Boîtes à outils : Signal Processing Toolbox (xcorr, hanning),
%   Control System Toolbox (c2d, lsim, dlyap, freqresp).
%   Fonctions fournies par le cours (../lib) : defplot, tlabel.

clear; close all; clc;

% Chemins relatifs à l'emplacement du script
racine = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(racine,'lib'));
addpath(fullfile(racine,'data'));

%% 1 Analyse spectrale par la technique du périodogramme

%% 1.1 Fonction d'autocorrélation d'un bruit pseudo-blanc gaussien
% Période d'échantillonnage
dt = 0.1;

% Nombre de points
nt = 512;

% Temps
T = 0:dt:(nt-1)*dt;

% Bruit pseudo-blanc gaussien, moyenne nulle, variance 2
u1 = sqrt(2)*randn(nt,1);

% Tracé du bruit en fonction du temps
figure
plot(T,u1);
title('Bruit pseudo-blanc gaussien (variance 2)');
xlabel('t (s)');
ylabel('u(t)');
xlim([0 nt*dt])

% Calcul de la fonction d'autocorrélation (fonction xcorr).
% Pour un vecteur de longueur nt, xcorr renvoie 2*nt-1 valeurs ; le
% décalage nul correspond à l'élément nt (milieu de la séquence).
phi = xcorr(u1);

% Tracé de la fonction d'autocorrélation (estimateur biaisé : division par nt)
figure
plot((-(nt-1):nt-1)*dt, phi/nt);
title("Fonction d'autocorrélation du bruit");
xlabel('\tau (s)');
ylabel('R_u(\tau)');

%% 1.2 Périodogramme d'un signal sinusoïdal non bruité
w  = 2.4;                 % fréquence de la sinusoïde (Hz)
u2 = sin(2*pi*w*T');

% Périodogramme de u2 (spectre recentré sur la fréquence nulle)
U2  = fft(u2);
U2  = [U2(nt/2+1:nt); U2(1:nt/2)];
Phi = (dt/nt)*abs(U2).^2;
f   = (-nt/2:nt/2-1)/(nt*dt);

% Tracé de la DSP
figure
plot(f,Phi);
title("DSP d'un signal sinusoïdal (périodogramme)");
xlabel('f (Hz)');
ylabel('DSP');

% Puissance du signal (valeur théorique A^2/2 = 0,5)
Pu = trapz(f,Phi);
fprintf('Puissance de la sinusoïde : %.4f (théorie : 0.5)\n', Pu);

%% 1.3 Périodogramme d'un signal sinusoïdal bruité
u = u1 + u2;

% Tracé du signal en fonction du temps
figure
plot(T,u)
title('Signal sinusoïdal bruité');
xlabel('t (s)');
ylabel('u(t)');
xlim([0 nt*dt])

% Périodogramme de u
U   = fft(u);
U   = [U(nt/2+1:nt); U(1:nt/2)];
Phi = (dt/nt)*abs(U).^2;
f   = (-nt/2:nt/2-1)/nt/dt;

% Tracé de la DSP
figure
plot(f, Phi);
title("DSP d'un signal sinusoïdal bruité");
xlabel('f (Hz)');
ylabel('DSP');

%% Évaluation statistique du périodogramme sur 500 simulations
% Nombre de points (deux cas étudiés dans le compte rendu : 64 et 512)
nt = 512;
%nt = 64;

T = 0:dt:(nt-1)*dt;

Phin = zeros(500,nt);

for i = 1:500
    u = sin(2*pi*2.4*T') + sqrt(2)*randn(nt,1);

    U   = fft(u);
    U   = [U(nt/2+1:nt); U(1:nt/2)];
    Phi = (dt/nt)*abs(U).^2;

    Phin(i,:) = Phi';
end

f = (-nt/2:nt/2-1)/nt/dt;

% Tracé de la moyenne de la DSP (moyenne sur les simulations)
Phim = mean(Phin,1);

figure
plot(f, Phim);
title(sprintf('Moyenne du périodogramme (500 simulations, nt = %d)', nt));
xlabel('f (Hz)');

% Tracé de l'écart type de la DSP
Phiv = std(Phin,0,1);

figure
plot(f, Phiv);
title(sprintf('Écart type du périodogramme (500 simulations, nt = %d)', nt));
xlabel('f (Hz)');

%% 2 Identification des modes de flottement par une méthode spectrale

% Chargement des données (modèle de référence sysref5)
load(fullfile(racine,'data','DataBE2.mat'), 'sysref5');

%% 2.1 Réponse du modèle de référence à une excitation bruit blanc
% Période d'échantillonnage
dt = 1/128;

% Temps
T = 0:dt:128;

% Nombre de points
nt = length(T);

% Sollicitation bruit pseudo-blanc, densité spectrale = 1
U = randn(nt,1)/sqrt(dt);

figure
plot(T,U);
title('Sollicitation : bruit pseudo-blanc de densité spectrale unité');
xlabel('t (s)');
ylabel('U');
xlim([0 nt*dt])

% Modèle de référence continu
sysrefc = sysref5;

% Modèle de référence discret
sysrefd = c2d(sysrefc,dt);

% Simulation temporelle
Y = lsim(sysrefd,U,T);

figure
plot(T,Y);
title('Réponse du modèle de référence au bruit pseudo-blanc');
xlabel('t (s)');
ylabel('Y');
xlim([0 nt*dt])

% Variance de la sortie
sigy2 = var(Y);

% Variance théorique (équation de Lyapunov discrète, fonction dlyap) :
% A*P*A' - P + B*Q*B' = 0 avec Q = 1/dt, puis Py = C*P*C' + D*Q*D'
P  = dlyap(sysrefd.a, sysrefd.b*sysrefd.b'/dt);
Py = sysrefd.c*P*sysrefd.c' + sysrefd.d*(1/dt)*sysrefd.d';

fprintf('Variance de la sortie : mesurée = %.2f, théorique = %.2f\n', sigy2, Py);

%% 2.2 Gain et phase de la fonction de transfert du modèle de référence
% Bande de fréquence d'analyse (Hz)
Flim = [1 4];

% Grille de fréquences
freq0 = Flim(1):0.01:Flim(2);

% Réponse fréquentielle du modèle discret de référence
% (freqresp attend des pulsations en rad/s)
omega  = 2*pi*freq0;
tfsysd = squeeze(freqresp(sysrefd, omega));

% Gain de la fonction de transfert
gainsysd = abs(tfsysd);

% Phase de la fonction de transfert (en degrés)
phasesysd = 180/pi * unwrap(angle(tfsysd));

figure

% Tracé du gain de la fonction de transfert (échelle linéaire)
defplot(2,1,1,1)
plot(freq0,gainsysd,'r')
hold on
ylabel('Gain');
title('Fonction de transfert du modèle de référence discret');

% Tracé de la phase de la fonction de transfert (en degrés)
defplot(2,1,2,1)
plot(freq0,phasesysd,'r')
hold on
ylabel('Phase (°)');
xlabel('f (Hz)');

%% 2.3 Estimation spectrale de la fonction de transfert par la méthode de Welch
% Les estimées de chaque tirage sont superposées (en cyan) sur la figure
% de la section 2.2.

% Paramètres de la méthode de Welch (sections 2.4 et 2.5 du compte rendu)
% Nombre de points du périodogramme de base (longueur des segments)
N = 2048;
%N = 4096;
%N = 8192;

% Pondération de Hanning (ou fenêtre rectangulaire)
WP = hanning(N);
%WP = rectwin(N);

% Nombre de points de recouvrement
R = 0;
%R = round(0.5*N);
%R = round(0.8*N);

% Présence du bruit de mesure (S/B = 5)
avecBruitMesure = true;

nTirages = 100;
hfreqs = [];    % estimées de la fonction de transfert (une ligne par tirage)

% Boucle sur les tirages aléatoires
for k = 1:nTirages

    % Simulation des mesures
    T  = 0:dt:128;
    nt = length(T);

    % Sollicitation bruit pseudo-blanc, densité spectrale = 1
    U = randn(nt,1)/sqrt(dt);

    % Réponse du modèle de référence
    Y = lsim(sysrefd,U,T);

    % Simulation du bruit de mesure : bruit pseudo-blanc, S/B = 5
    % (écart type du bruit = écart type théorique de la sortie / 5)
    if avecBruitMesure
        Y = Y + sqrt(Py/25)*randn(nt,1);
    end

    % Méthode de Welch
    % Indices des points dans la fenêtre glissante
    ij = 1:N;

    PUU = zeros(N,1);
    PUY = zeros(N,1);

    % Facteur de normalisation de la fenêtre de pondération
    UU = sum(WP.^2)/length(WP);

    while 1
        % Périodogramme des points d'indice ij situés dans la fenêtre glissante
        % Transformée de Fourier de l'entrée pondérée
        FU = fft(U(ij).*WP);

        % Transformée de Fourier de la sortie pondérée
        FY = fft(Y(ij).*WP);

        % Densité spectrale de l'entrée
        PUU = PUU + abs(FU).^2*dt/(N*UU);

        % Densité spectrale croisée entrée-sortie
        PUY = PUY + (conj(FU).*FY)*dt/(N*UU);

        % Déplacement des points de la fenêtre glissante
        ij = ij + N - R;

        % Fin du moyennage des périodogrammes lorsque tous les points ont
        % été traités
        if max(ij) > nt, break; end
    end

    % Estimation spectrale (identification non paramétrique) de la
    % fonction de transfert
    Hfreq = PUY./PUU;

    % Fréquences des points de la fonction de transfert (de 0 à 1/dt)
    Freq = (0:N-1)/dt/N;

    % Sélection des points situés dans la bande de fréquence d'analyse
    Jlim  = find(Flim(1) <= Freq & Freq <= Flim(2));
    freq  = Freq(Jlim);
    hfreq = Hfreq(Jlim);

    hfreqs(k,:) = hfreq.'; %#ok<AGROW>

    % Tracé du gain de l'estimée de la fonction de transfert
    defplot(2,1,1,1)
    plot(freq,abs(hfreq),'c');
    hold on

    % Tracé de la phase de l'estimée de la fonction de transfert
    defplot(2,1,2,1)
    plot(freq,180/pi*unwrap(angle(hfreq)),'c');
    hold on
end

% Tracé du gain du modèle de référence et de l'estimée moyenne
defplot(2,1,1,1)
plot(freq0,gainsysd,'r')
hold on
plot(freq,abs(mean(hfreqs,1)),'b')
ylabel('Gain');
tlabel('r','Modèle de référence',0,0.8);
tlabel('b','Estimée moyenne',0,0.4);

% Écriture du nombre de fenêtres de la méthode de Welch
Pf = floor((nt-N)/(N-R)) + 1;
text(0.75,0.8,['Nombre de fenêtres = ',num2str(Pf)],'Units','normalized');

% Tracé de la phase du modèle de référence et de l'estimée moyenne
defplot(2,1,2,1)
plot(freq0,phasesysd,'r')
hold on
plot(freq,180/pi*unwrap(angle(mean(hfreqs,1))),'b')
ylabel('Phase (°)');
xlabel('f (Hz)');
